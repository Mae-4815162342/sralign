//! Minimizer index (minimap2 design) + 4-bit packed reference.
//!
//! * Every (w,k)-minimizer of the reference is recorded with its *global* position
//!   (offset in the packed reference) and strand: `value = global_pos << 1 | strand`.
//! * Minimizers are grouped by hash in a bucketed table: the top `b` bits of the hash
//!   select a bucket (`bucket_off`), the remaining bits are stored as a 32-bit key,
//!   sorted inside the bucket. A lookup costs ~2 cache misses (no FM-index walk, no
//!   suffix-array locate). Minimizers occurring once store their position directly in
//!   the value; others point to a run of positions in `pos`.
//! * The reference itself is stored 4 bits/base in chromosome order (N preserved) for
//!   the extension step and is uploaded as-is to the GPU.
//!
//! The index is a single file of 8-byte aligned sections, memory-mapped at load time.

use crate::alphabet::{N, OOB};
use crate::fasta;
use crate::minimizer::sketch;
use anyhow::{bail, Context, Result};
use memmap2::Mmap;
use rayon::prelude::*;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::sync::Arc;

const MAGIC: u64 = u64::from_le_bytes(*b"SRALIGN2");
const VERSION: u64 = 2;
const HEADER_WORDS: usize = 64;
const SINGLE: u64 = 1 << 63;
const CNT_BITS: u32 = 24;
const CNT_MAX: u64 = (1 << CNT_BITS) - 1;

/// Either an owned vector or a window in a memory-mapped index file.
pub enum Store {
    Owned(Vec<u64>),
    Mapped { map: Arc<Mmap>, off: usize, len: usize },
}

impl Store {
    #[inline(always)]
    pub fn as_slice(&self) -> &[u64] {
        match self {
            Store::Owned(v) => v,
            Store::Mapped { map, off, len } => unsafe {
                let p = map.as_ptr() as *const u64;
                std::slice::from_raw_parts(p.add(*off), *len)
            },
        }
    }
}

/// Positions of a minimizer in the reference (`global_pos << 1 | strand`).
pub enum Hits<'a> {
    None,
    One(u64),
    Many(&'a [u64]),
}

impl Hits<'_> {
    pub fn len(&self) -> usize {
        match self {
            Hits::None => 0,
            Hits::One(_) => 1,
            Hits::Many(s) => s.len(),
        }
    }
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

pub struct Index {
    pub k: usize,
    pub w: usize,
    bbits: u32,
    pub names: Vec<String>,
    chrom_tab: Store, // pairs (len, nibble offset)
    refpack: Store,
    bucket_off: Store,
    keys: Store, // u32 keys packed two per word
    vals: Store,
    pos: Store,
    pub n_minimizers: u64,
}

impl Index {
    // ------------------------------------------------------------------ reference
    pub fn n_chroms(&self) -> usize {
        self.names.len()
    }
    pub fn chrom_len(&self, c: usize) -> u64 {
        self.chrom_tab.as_slice()[2 * c]
    }
    /// Offset (in 4-bit units) of chromosome `c` in the packed reference.
    pub fn chrom_nib(&self, c: usize) -> u64 {
        self.chrom_tab.as_slice()[2 * c + 1]
    }
    pub fn refpack(&self) -> &[u64] {
        self.refpack.as_slice()
    }
    pub fn size_bytes(&self) -> u64 {
        8 * (self.refpack().len() + self.bucket_off.as_slice().len() + self.keys.as_slice().len() + self.vals.as_slice().len() + self.pos.as_slice().len())
            as u64
    }

    /// Map a global (packed-reference) offset to (chromosome, position).
    #[inline]
    pub fn global_to_chrom(&self, g: u64) -> (u32, u64) {
        let t = self.chrom_tab.as_slice();
        let n = t.len() / 2;
        let (mut lo, mut hi) = (0usize, n);
        while hi - lo > 1 {
            let mid = (lo + hi) / 2;
            if t[2 * mid + 1] <= g {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        (lo as u32, g - t[2 * lo + 1])
    }

    #[inline(always)]
    pub fn ref_base(&self, chrom: usize, pos: u64) -> u8 {
        let off = self.chrom_nib(chrom) + pos;
        let w = self.refpack.as_slice()[(off / 16) as usize];
        ((w >> ((off % 16) * 4)) & 0xF) as u8
    }

    /// Fill `out` with reference codes for [start, start+len) on `chrom`;
    /// positions outside the chromosome are marked OOB.
    pub fn fill_window(&self, chrom: usize, start: i64, len: usize, out: &mut Vec<u8>) {
        out.clear();
        out.reserve(len);
        let clen = self.chrom_len(chrom) as i64;
        let nib = self.chrom_nib(chrom);
        let rp = self.refpack.as_slice();
        for p in start..start + len as i64 {
            if p < 0 || p >= clen {
                out.push(OOB);
            } else {
                let off = nib + p as u64;
                out.push(((rp[(off / 16) as usize] >> ((off % 16) * 4)) & 0xF) as u8);
            }
        }
    }

    // ------------------------------------------------------------------ minimizer table
    #[inline(always)]
    fn keys32(&self) -> &[u32] {
        let k = self.keys.as_slice();
        unsafe { std::slice::from_raw_parts(k.as_ptr() as *const u32, k.len() * 2) }
    }

    #[inline(always)]
    fn prefetch<T>(p: *const T) {
        #[cfg(target_arch = "x86_64")]
        unsafe {
            std::arch::x86_64::_mm_prefetch(p as *const i8, std::arch::x86_64::_MM_HINT_T0);
        }
        #[cfg(not(target_arch = "x86_64"))]
        let _ = p;
    }

    /// Software prefetch of the bucket directory entry for `h` (stage 1).
    #[inline(always)]
    pub fn prefetch_bucket(&self, h: u64) {
        let b = (h >> (2 * self.k as u32 - self.bbits)) as usize;
        Self::prefetch(self.bucket_off.as_slice().as_ptr().wrapping_add(b));
    }

    /// Software prefetch of the keys and values of the bucket of `h` (stage 2).
    #[inline(always)]
    pub fn prefetch_keys(&self, h: u64) {
        let b = (h >> (2 * self.k as u32 - self.bbits)) as usize;
        let s = self.bucket_off.as_slice()[b] as usize;
        Self::prefetch(self.keys32().as_ptr().wrapping_add(s));
        Self::prefetch(self.vals.as_slice().as_ptr().wrapping_add(s));
    }

    /// Look up a minimizer hash.
    #[inline]
    pub fn lookup(&self, h: u64) -> Hits<'_> {
        let rem_bits = 2 * self.k as u32 - self.bbits;
        let b = (h >> rem_bits) as usize;
        let key = (h & ((1u64 << rem_bits) - 1)) as u32;
        let off = self.bucket_off.as_slice();
        let (s, e) = (off[b] as usize, off[b + 1] as usize);
        let keys = &self.keys32()[s..e];
        // buckets are small (~8-16 keys): binary search on sorted keys
        match keys.binary_search(&key) {
            Ok(i) => {
                let v = self.vals.as_slice()[s + i];
                if v & SINGLE != 0 {
                    Hits::One(v & !SINGLE)
                } else {
                    let o = (v >> CNT_BITS) as usize;
                    let c = (v & CNT_MAX) as usize;
                    Hits::Many(&self.pos.as_slice()[o..o + c])
                }
            }
            Err(_) => Hits::None,
        }
    }

    // ------------------------------------------------------------------ build
    pub fn build(fasta_path: &Path, out: &Path, k: usize, w: usize) -> Result<()> {
        if !(10..=28).contains(&k) {
            bail!("-k must be in 10..=28");
        }
        if !(1..=64).contains(&w) {
            bail!("-w must be in 1..=64");
        }
        let t0 = std::time::Instant::now();
        let mut names = Vec::new();
        let mut chrom_tab: Vec<u64> = Vec::new();
        let mut refpack: Vec<u64> = Vec::new();
        let mut nib: u64 = 0;
        let mut mins: Vec<(u64, u64)> = Vec::new();
        fasta::for_each_record(fasta_path, |name, seq| {
            names.push(name);
            chrom_tab.push(seq.len() as u64);
            chrom_tab.push(nib);
            let base = nib;
            refpack.resize(((nib + seq.len() as u64) / 16 + 1) as usize, 0);
            for &b in &seq {
                refpack[(nib / 16) as usize] |= (b.min(N) as u64) << ((nib % 16) * 4);
                nib += 1;
            }
            sketch(&seq, k, w, |m| mins.push((m.hash, ((base + m.pos as u64) << 1) | m.strand as u64)));
            Ok(())
        })?;
        if names.is_empty() {
            bail!("no sequence found in {}", fasta_path.display());
        }
        log::info!("reference: {} sequences, {} bp, {} minimizers (k={k}, w={w}) ({:.1}s)", names.len(), nib, mins.len(), t0.elapsed().as_secs_f64());
        mins.par_sort_unstable();
        // distinct keys
        let mut n_keys = 0usize;
        for i in 0..mins.len() {
            if i == 0 || mins[i].0 != mins[i - 1].0 {
                n_keys += 1;
            }
        }
        let lg = (usize::BITS - n_keys.max(1).leading_zeros()) as i64;
        let mut bbits = (lg - 4).clamp(8, 26) as u32;
        bbits = bbits.max((2 * k as u32).saturating_sub(32)).min(2 * k as u32);
        let rem_bits = 2 * k as u32 - bbits;
        let nb = 1usize << bbits;
        let mut bucket_off = vec![0u64; nb + 1];
        let mut keys32: Vec<u32> = Vec::with_capacity(n_keys + 1);
        let mut vals: Vec<u64> = Vec::with_capacity(n_keys);
        let mut pos: Vec<u64> = Vec::new();
        let mut i = 0usize;
        while i < mins.len() {
            let h = mins[i].0;
            let mut j = i + 1;
            while j < mins.len() && mins[j].0 == h {
                j += 1;
            }
            let b = (h >> rem_bits) as usize;
            bucket_off[b + 1] += 1;
            keys32.push((h & ((1u64 << rem_bits) - 1)) as u32);
            if j - i == 1 {
                vals.push(mins[i].1 | SINGLE);
            } else {
                let c = ((j - i) as u64).min(CNT_MAX);
                vals.push(((pos.len() as u64) << CNT_BITS) | c);
                pos.extend(mins[i..i + c as usize].iter().map(|x| x.1));
            }
            i = j;
        }
        for b in 0..nb {
            bucket_off[b + 1] += bucket_off[b];
        }
        let n_min = mins.len() as u64;
        drop(mins);
        if keys32.len() % 2 == 1 {
            keys32.push(0);
        }
        let keys: Vec<u64> = keys32.chunks(2).map(|c| c[0] as u64 | ((c[1] as u64) << 32)).collect();
        let idx = Index {
            k,
            w,
            bbits,
            names,
            chrom_tab: Store::Owned(chrom_tab),
            refpack: Store::Owned(refpack),
            bucket_off: Store::Owned(bucket_off),
            keys: Store::Owned(keys),
            vals: Store::Owned(vals),
            pos: Store::Owned(pos),
            n_minimizers: n_min,
        };
        idx.save(out)?;
        log::info!("index written to {} ({} distinct minimizers, {:.1}s)", out.display(), n_keys, t0.elapsed().as_secs_f64());
        Ok(())
    }

    // ------------------------------------------------------------------ I/O
    pub fn save(&self, path: &Path) -> Result<()> {
        let f = File::create(path).with_context(|| format!("cannot create {}", path.display()))?;
        let mut w = BufWriter::with_capacity(1 << 22, f);
        let sections: [&[u64]; 6] = [
            self.chrom_tab.as_slice(),
            self.refpack.as_slice(),
            self.bucket_off.as_slice(),
            self.keys.as_slice(),
            self.vals.as_slice(),
            self.pos.as_slice(),
        ];
        let mut names_bytes = Vec::new();
        for nm in &self.names {
            names_bytes.extend_from_slice(nm.as_bytes());
            names_bytes.push(b'\n');
        }
        while names_bytes.len() % 8 != 0 {
            names_bytes.push(0);
        }
        let mut header = vec![0u64; HEADER_WORDS];
        header[0] = MAGIC;
        header[1] = VERSION;
        header[2] = self.k as u64;
        header[3] = self.w as u64;
        header[4] = self.bbits as u64;
        header[5] = self.names.len() as u64;
        header[6] = self.n_minimizers;
        let mut off = HEADER_WORDS as u64;
        for (i, s) in sections.iter().enumerate() {
            header[16 + 2 * i] = off;
            header[17 + 2 * i] = s.len() as u64;
            off += s.len() as u64;
        }
        header[30] = off;
        header[31] = names_bytes.len() as u64;
        for x in &header {
            w.write_all(&x.to_le_bytes())?;
        }
        for s in sections {
            let bytes = unsafe { std::slice::from_raw_parts(s.as_ptr() as *const u8, s.len() * 8) };
            w.write_all(bytes)?;
        }
        w.write_all(&names_bytes)?;
        w.flush()?;
        Ok(())
    }

    /// Memory-map an index file (instant load; pages are shared between processes).
    pub fn load(path: &Path, populate: bool) -> Result<Index> {
        let f = File::open(path).with_context(|| format!("cannot open index {}", path.display()))?;
        let mut opts = memmap2::MmapOptions::new();
        if populate {
            opts.populate();
        }
        let map = Arc::new(unsafe { opts.map(&f)? });
        if map.len() < HEADER_WORDS * 8 {
            bail!("{} is not a sralign index", path.display());
        }
        let words = unsafe { std::slice::from_raw_parts(map.as_ptr() as *const u64, HEADER_WORDS) };
        if words[0] == u64::from_le_bytes(*b"SRALIGN1") {
            bail!("{} was built by sralign 0.1 (FM-index); rebuild it with 'sralign index'", path.display());
        }
        if words[0] != MAGIC {
            bail!("{} is not a sralign index (bad magic)", path.display());
        }
        if words[1] != VERSION {
            bail!("index version {} unsupported (expected {})", words[1], VERSION);
        }
        let sec = |i: usize| -> Store { Store::Mapped { map: map.clone(), off: words[16 + 2 * i] as usize, len: words[17 + 2 * i] as usize } };
        let noff = words[30] as usize * 8;
        let nlen = words[31] as usize;
        let names: Vec<String> = String::from_utf8_lossy(&map[noff..noff + nlen]).trim_end_matches('\0').lines().map(|s| s.to_string()).collect();
        let idx = Index {
            k: words[2] as usize,
            w: words[3] as usize,
            bbits: words[4] as u32,
            names,
            chrom_tab: sec(0),
            refpack: sec(1),
            bucket_off: sec(2),
            keys: sec(3),
            vals: sec(4),
            pos: sec(5),
            n_minimizers: words[6],
        };
        if idx.names.len() as u64 != words[5] {
            bail!("corrupted index: chromosome names");
        }
        Ok(idx)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::alphabet::encode_into;
    use crate::minimizer::sketch_vec;

    fn rnd_seq(seed: &mut u64, n: usize) -> String {
        (0..n)
            .map(|_| {
                *seed ^= *seed << 13;
                *seed ^= *seed >> 7;
                *seed ^= *seed << 17;
                b"ACGT"[(*seed % 4) as usize] as char
            })
            .collect()
    }

    #[test]
    fn build_and_lookup() {
        let dir = std::env::temp_dir().join(format!("sralign_idx_test_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let mut seed = 42u64;
        let c1 = format!("{}NNNNN{}", rnd_seq(&mut seed, 3000), rnd_seq(&mut seed, 2000));
        let c2 = format!("NN{}", rnd_seq(&mut seed, 4000));
        let fa = dir.join("ref.fa");
        std::fs::write(&fa, format!(">chr1 x\n{c1}\n>chr2\n{c2}\n")).unwrap();
        let ix = dir.join("ref.sri");
        Index::build(&fa, &ix, 15, 5).unwrap();
        let idx = Index::load(&ix, false).unwrap();
        assert_eq!(idx.names, vec!["chr1", "chr2"]);
        assert_eq!(idx.chrom_len(0), 5005);
        assert_eq!(idx.ref_base(0, 3002), N);
        // every minimizer of a read taken from chr2 must be found at the right place
        let mut e = Vec::new();
        encode_into(&c2.as_bytes()[1000..1100], &mut e);
        let mut mins = Vec::new();
        sketch_vec(&e, 15, 5, &mut mins);
        assert!(!mins.is_empty());
        for m in &mins {
            let want = idx.chrom_nib(1) + 1000 + m.pos as u64;
            let ok = match idx.lookup(m.hash) {
                Hits::One(v) => v >> 1 == want,
                Hits::Many(s) => s.iter().any(|v| v >> 1 == want),
                Hits::None => false,
            };
            assert!(ok, "minimizer at {} not found", m.pos);
            assert_eq!(idx.global_to_chrom(want), (1, 1000 + m.pos as u64));
        }
        std::fs::remove_dir_all(&dir).ok();
    }
}
