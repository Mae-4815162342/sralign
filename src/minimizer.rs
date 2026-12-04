//! (w,k)-minimizer sketching, as in minimap2 (Li 2016, 2018).
//!
//! A k-mer is represented by its canonical form (the smaller of the forward and
//! reverse-complement 2-bit encodings, strand-symmetric k-mers are skipped) hashed with
//! minimap2's invertible integer hash. In every window of `w` consecutive k-mers the
//! k-mer with the smallest hash is selected; consecutive identical selections are
//! reported once. Positions are the 0-based coordinate of the *last* base of the k-mer.

/// minimap2's invertible 64-bit integer hash restricted to `mask` bits.
#[inline(always)]
pub fn hash64(key: u64, mask: u64) -> u64 {
    let mut key = (!key).wrapping_add(key << 21) & mask;
    key ^= key >> 24;
    key = (key.wrapping_add(key << 3)).wrapping_add(key << 8) & mask;
    key ^= key >> 14;
    key = (key.wrapping_add(key << 2)).wrapping_add(key << 4) & mask;
    key ^= key >> 28;
    key = key.wrapping_add(key << 31) & mask;
    key
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Minimizer {
    pub hash: u64,
    /// 0-based position of the last base of the k-mer
    pub pos: u32,
    /// 0 if the forward k-mer is the canonical one, 1 if the reverse complement is
    pub strand: u8,
}

/// Compute the (w,k)-minimizers of an encoded sequence (codes 0..3, >3 = N), calling
/// `emit` for each. O(n) with a monotone deque.
pub fn sketch<F: FnMut(Minimizer)>(seq: &[u8], k: usize, w: usize, mut emit: F) {
    debug_assert!((1..=28).contains(&k) && w >= 1);
    let mask = (1u64 << (2 * k)) - 1;
    let shift = 2 * (k - 1);
    let mut fwd = 0u64;
    let mut rev = 0u64;
    let mut l = 0usize; // length of the current N-free stretch
    // deque of candidate (hash, pos, strand, kmer index) with increasing hash
    let mut dq: std::collections::VecDeque<(u64, u32, u8, usize)> = std::collections::VecDeque::with_capacity(w + 1);
    let mut kidx = 0usize; // index of the k-mer within the current stretch
    let mut last_emitted: Option<u32> = None;
    for (i, &c) in seq.iter().enumerate() {
        if c > 3 {
            l = 0;
            dq.clear();
            kidx = 0;
            continue;
        }
        fwd = ((fwd << 2) | c as u64) & mask;
        rev = (rev >> 2) | (((3 - c) as u64) << shift);
        l += 1;
        if l < k {
            continue;
        }
        let ki = kidx;
        kidx += 1;
        if fwd != rev {
            let (canon, strand) = if fwd < rev { (fwd, 0u8) } else { (rev, 1u8) };
            let h = hash64(canon, mask);
            while let Some(&(bh, _, _, _)) = dq.back() {
                if bh > h {
                    dq.pop_back();
                } else {
                    break;
                }
            }
            dq.push_back((h, i as u32, strand, ki));
        }
        // drop k-mers that left the window [ki+1-w, ki]
        while let Some(&(_, _, _, fk)) = dq.front() {
            if fk + w <= ki {
                dq.pop_front();
            } else {
                break;
            }
        }
        if ki + 1 >= w {
            if let Some(&(h, p, s, _)) = dq.front() {
                if last_emitted != Some(p) {
                    emit(Minimizer { hash: h, pos: p, strand: s });
                    last_emitted = Some(p);
                }
            }
        }
    }
}

/// Collect minimizers in a vector.
pub fn sketch_vec(seq: &[u8], k: usize, w: usize, out: &mut Vec<Minimizer>) {
    out.clear();
    sketch(seq, k, w, |m| out.push(m));
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::alphabet::{encode_into, revcomp_into};

    fn naive(seq: &[u8], k: usize, w: usize) -> Vec<(u64, u32)> {
        let mask = (1u64 << (2 * k)) - 1;
        let mut kmers: Vec<Option<(u64, u32)>> = Vec::new();
        for i in k - 1..seq.len() {
            let s = &seq[i + 1 - k..=i];
            let mut f = 0u64;
            let mut r = 0u64;
            for (j, &c) in s.iter().enumerate() {
                f = (f << 2) | c as u64;
                r |= ((3 - s[k - 1 - j]) as u64) << (2 * (k - 1 - j));
            }
            kmers.push(if f == r { None } else { Some((hash64(f.min(r), mask), i as u32)) });
        }
        let mut out: Vec<(u64, u32)> = Vec::new();
        for st in 0..=kmers.len().saturating_sub(w) {
            let mut best: Option<(u64, u32)> = None;
            for x in kmers[st..st + w].iter().flatten() {
                if best.map_or(true, |b| x.0 < b.0) {
                    best = Some(*x);
                }
            }
            if let Some(b) = best {
                if out.last().map(|o| o.1) != Some(b.1) {
                    out.push(b);
                }
            }
        }
        out
    }

    #[test]
    fn matches_naive_and_is_strand_symmetric() {
        let mut s = 12345u64;
        let seq: Vec<u8> = (0..3000)
            .map(|_| {
                s ^= s << 13;
                s ^= s >> 7;
                s ^= s << 17;
                (s % 4) as u8
            })
            .collect();
        for (k, w) in [(15, 10), (21, 11), (11, 5)] {
            let mut got = Vec::new();
            sketch(&seq, k, w, |m| got.push((m.hash, m.pos)));
            assert_eq!(got, naive(&seq, k, w), "k={k} w={w}");
        }
        // reverse complement has the same minimizer hashes (with mirrored positions)
        let ascii: Vec<u8> = seq.iter().map(|&c| b"ACGT"[c as usize]).collect();
        let mut e = Vec::new();
        encode_into(&ascii, &mut e);
        let mut rc = Vec::new();
        revcomp_into(&e, &mut rc);
        let mut a = Vec::new();
        let mut b = Vec::new();
        sketch(&e, 21, 11, |m| a.push(m.hash));
        sketch(&rc, 21, 11, |m| b.push(m.hash));
        a.sort();
        b.sort();
        let common = a.iter().filter(|h| b.binary_search(h).is_ok()).count();
        assert!(common as f64 > 0.95 * a.len() as f64);
    }

    #[test]
    fn n_breaks_kmers() {
        let mut v = vec![0u8, 1, 2, 3, 0, 1, 2, 3, 3, 2, 1, 0, 1, 1, 2, 2, 3, 3, 0, 0, 1, 2];
        v[10] = 4;
        let mut got = Vec::new();
        sketch(&v, 5, 2, |m| got.push(m.pos));
        assert!(got.iter().all(|&p| !(10..15).contains(&(p as usize))));
    }
}
