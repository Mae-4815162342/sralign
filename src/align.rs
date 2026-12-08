//! Read alignment: minimap2-style seed-chain-extend.
//!
//! For each read:
//! 1. compute its (w,k)-minimizers and look them up in the minimizer index; every
//!    match is an *anchor* (strand, reference position, read position). Minimizers
//!    occurring more than `max_occ` times are skipped (repeat rescue samples them only
//!    if nothing else matched);
//! 2. chain anchors with minimap2's chaining DP (gap cost 0.01·k·|d| + 0.5·log2|d|);
//!    every chain scoring at least `chain_ratio` x the best one becomes a candidate locus;
//! 3. extend candidates by score order: an ungapped alignment on the chain diagonal is
//!    accepted when no gapped alignment can beat it, otherwise a banded affine-gap DP
//!    is run (bowtie2 scoring), stopping after `-D` extensions that improve neither
//!    best nor second-best;
//! 4. traceback the best hit, compute MAPQ from best/second-best (bowtie2 V2 model).
//!
//! Paired-end reads are aligned mate by mate, then paired (concordance on orientation
//! and fragment length) with DP-based mate rescue when only one mate is placed.
//!
//! The DP step can be offloaded to the GPU as a batch (see `gpu`).

use crate::alphabet::{encode_into, revcomp_ascii, revcomp_into};
use crate::bam::{SamRec, TagVal};
use crate::dp::{dp_align, dp_score, nm_md, ungapped_fast, Aln, DpBuf, ScoreHit, NEG};
use crate::fastq::Read;
use crate::index::{Hits, Index};
use crate::minimizer::{sketch_vec, Minimizer};
use crate::scoring::{Effort, Scoring};
use rayon::prelude::*;
use std::cell::RefCell;
use std::sync::atomic::{AtomicU64, Ordering};

// ---------------------------------------------------------------- configuration

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Orientation {
    FR,
    RF,
    FF,
}

#[derive(Clone, Debug)]
pub struct PairCfg {
    pub minins: i64,
    pub maxins: i64,
    pub orient: Orientation,
    pub no_mixed: bool,
    pub no_discordant: bool,
    /// infer the fragment-length range from the data (when -I/-X were not given)
    pub auto_insert: bool,
    /// infer the mate orientation from the data (when --fr/--rf/--ff was not given)
    pub auto_orient: bool,
}

impl Default for PairCfg {
    fn default() -> Self {
        PairCfg {
            minins: 0,
            maxins: 500,
            orient: Orientation::FR,
            no_mixed: false,
            no_discordant: false,
            auto_insert: true,
            auto_orient: true,
        }
    }
}

/// Library model inferred from confidently placed pairs (like bwa mem does).
#[derive(Clone, Debug)]
pub struct PairModel {
    pub orient: Orientation,
    pub minins: i64,
    pub maxins: i64,
    pub median: i64,
    pub q25: i64,
    pub q75: i64,
    /// pairs used for the estimate
    pub n: usize,
    /// share of the used pairs in each orientation (FR, RF, FF)
    pub orient_frac: [f64; 3],
}

impl PairModel {
    pub fn describe(&self) -> String {
        format!(
            "paired-end library: {:?} ({:.0}% FR / {:.0}% RF / {:.0}% FF), fragment median {} bp (IQR {}-{}), concordant if {}-{} bp ({} unique pairs)",
            self.orient,
            100.0 * self.orient_frac[0],
            100.0 * self.orient_frac[1],
            100.0 * self.orient_frac[2],
            self.median,
            self.q25,
            self.q75,
            self.minins,
            self.maxins,
            self.n
        )
    }
}

/// Infer orientation and fragment-length range from mates that both have a single,
/// unambiguous hit on the same chromosome close to each other.
pub fn estimate_pair_model(cfg: &PairCfg, hp: &[(Vec<Hit>, Vec<Hit>)], m1: &[usize], m2: &[usize]) -> Option<PairModel> {
    let mut frags: [Vec<i64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    for (i, (h1, h2)) in hp.iter().enumerate() {
        if h1.len() != 1 || h2.len() != 1 {
            continue;
        }
        let (a, b) = (&h1[0], &h2[0]);
        if a.chrom != b.chrom {
            continue;
        }
        let (sa, ea) = (a.approx_start(m1[i]), a.end);
        let (sb, eb) = (b.approx_start(m2[i]), b.end);
        let frag = ea.max(eb) - sa.min(sb);
        if frag > 50_000 {
            continue;
        }
        let o = if a.strand == b.strand {
            2
        } else {
            let (plus_s, minus_s) = if a.strand == 0 { (sa, sb) } else { (sb, sa) };
            if plus_s <= minus_s {
                0
            } else {
                1
            }
        };
        frags[o].push(frag);
    }
    let total: usize = frags.iter().map(|v| v.len()).sum();
    if total < 100 {
        return None;
    }
    let o = if cfg.auto_orient {
        (0..3).max_by_key(|&i| frags[i].len()).unwrap()
    } else {
        match cfg.orient {
            Orientation::FR => 0,
            Orientation::RF => 1,
            Orientation::FF => 2,
        }
    };
    let v = &mut frags[o];
    if v.len() < 50 {
        return None;
    }
    v.sort_unstable();
    let q = |f: f64| v[((v.len() - 1) as f64 * f) as usize];
    let (q25, med, q75) = (q(0.25), q(0.5), q(0.75));
    let iqr = (q75 - q25).max(10);
    // bwa-like bounds; never stricter than bowtie2's default 0-500 window
    let minins = if cfg.auto_insert { (q25 - 3 * iqr).max(0).min(cfg.minins.max(0)) } else { cfg.minins };
    let maxins = if cfg.auto_insert { (q75 + 3 * iqr).clamp(500, 100_000) } else { cfg.maxins };
    let fr = |i: usize| frags[i].len() as f64 / total as f64;
    Some(PairModel {
        orient: [Orientation::FR, Orientation::RF, Orientation::FF][o],
        minins,
        maxins,
        median: med,
        q25,
        q75,
        n: total,
        orient_frac: [fr(0), fr(1), fr(2)],
    })
}

#[derive(Clone, Debug)]
pub struct AlignCfg {
    pub scoring: Scoring,
    pub effort: Effort,
    pub pair: PairCfg,
    /// cap on the DP band half-width
    pub max_band: usize,
    /// hits kept per mate for pairing
    pub pair_top: usize,
    /// do not output unaligned reads
    pub no_unal: bool,
    /// read group id added as RG:Z tag
    pub read_group: Option<String>,
}

impl AlignCfg {
    pub fn new(local: bool, preset: &str) -> Result<AlignCfg, String> {
        Ok(AlignCfg {
            scoring: Scoring::new(local),
            effort: Effort::preset(preset, local)?,
            pair: PairCfg::default(),
            max_band: 32,
            pair_top: 8,
            no_unal: false,
            read_group: None,
        })
    }
}

// ---------------------------------------------------------------- statistics

#[derive(Default)]
pub struct Stats {
    pub reads: AtomicU64,
    pub pairs: AtomicU64,
    pub unp_0: AtomicU64,
    pub unp_1: AtomicU64,
    pub unp_multi: AtomicU64,
    pub conc_0: AtomicU64,
    pub conc_1: AtomicU64,
    pub conc_multi: AtomicU64,
    pub discordant: AtomicU64,
    pub mates_0: AtomicU64,
    pub mates_1: AtomicU64,
    pub mates_multi: AtomicU64,
    pub dp_jobs: AtomicU64,
}

fn inc(a: &AtomicU64) {
    a.fetch_add(1, Ordering::Relaxed);
}

impl Stats {
    pub fn summary(&self) -> String {
        let g = |a: &AtomicU64| a.load(Ordering::Relaxed);
        let pct = |a: u64, b: u64| if b == 0 { 0.0 } else { 100.0 * a as f64 / b as f64 };
        let mut s = String::new();
        let pairs = g(&self.pairs);
        let reads = g(&self.reads);
        if pairs > 0 {
            s += &format!("{} reads; of these:\n", pairs);
            s += &format!("  {} ({:.2}%) were paired; of these:\n", pairs, 100.0);
            s += &format!("    {} ({:.2}%) aligned concordantly 0 times\n", g(&self.conc_0), pct(g(&self.conc_0), pairs));
            s += &format!("    {} ({:.2}%) aligned concordantly exactly 1 time\n", g(&self.conc_1), pct(g(&self.conc_1), pairs));
            s += &format!("    {} ({:.2}%) aligned concordantly >1 times\n", g(&self.conc_multi), pct(g(&self.conc_multi), pairs));
            s += &format!("    {} pairs aligned discordantly 1 time\n", g(&self.discordant));
            let m = g(&self.mates_0) + g(&self.mates_1) + g(&self.mates_multi);
            s += &format!("      {} mates make up the remaining pairs; of these:\n", m);
            s += &format!("        {} ({:.2}%) aligned 0 times\n", g(&self.mates_0), pct(g(&self.mates_0), m));
            s += &format!("        {} ({:.2}%) aligned exactly 1 time\n", g(&self.mates_1), pct(g(&self.mates_1), m));
            s += &format!("        {} ({:.2}%) aligned >1 times\n", g(&self.mates_multi), pct(g(&self.mates_multi), m));
            let aligned_mates = 2 * (g(&self.conc_1) + g(&self.conc_multi) + g(&self.discordant)) + g(&self.mates_1) + g(&self.mates_multi);
            s += &format!("{:.2}% overall alignment rate\n", pct(aligned_mates, 2 * pairs));
        } else {
            s += &format!("{} reads; of these:\n", reads);
            s += &format!("  {} ({:.2}%) were unpaired; of these:\n", reads, 100.0);
            s += &format!("    {} ({:.2}%) aligned 0 times\n", g(&self.unp_0), pct(g(&self.unp_0), reads));
            s += &format!("    {} ({:.2}%) aligned exactly 1 time\n", g(&self.unp_1), pct(g(&self.unp_1), reads));
            s += &format!("    {} ({:.2}%) aligned >1 times\n", g(&self.unp_multi), pct(g(&self.unp_multi), reads));
            s += &format!("{:.2}% overall alignment rate\n", pct(g(&self.unp_1) + g(&self.unp_multi), reads));
        }
        s
    }
}

// ---------------------------------------------------------------- per-read state

/// A read prepared for alignment (both strands encoded).
pub struct Prep {
    pub seq: [Vec<u8>; 2],
    pub qual: [Vec<u8>; 2],
    pub minsc: i32,
    pub perfect: i32,
    pub w: usize,
    pub hash: u64,
}

impl Prep {
    pub fn new(r: &Read, cfg: &AlignCfg) -> Prep {
        let mut f = Vec::new();
        encode_into(&r.seq, &mut f);
        let mut rc = Vec::new();
        revcomp_into(&f, &mut rc);
        let qf: Vec<u8> = r.qual.iter().map(|&q| q.saturating_sub(33)).collect();
        let qr: Vec<u8> = qf.iter().rev().copied().collect();
        let m = f.len();
        let mut h: u64 = 0xcbf29ce484222325;
        for &b in &r.seq {
            h ^= b as u64;
            h = h.wrapping_mul(0x100000001b3);
        }
        Prep {
            seq: [f, rc],
            qual: [qf, qr],
            minsc: cfg.scoring.min_score(m),
            perfect: cfg.scoring.perfect(m),
            w: cfg.scoring.max_gaps(m, cfg.max_band.min(64)),
            hash: h,
        }
    }
    pub fn len(&self) -> usize {
        self.seq[0].len()
    }
    pub fn is_empty(&self) -> bool {
        self.seq[0].is_empty()
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Cand {
    pub strand: u8,
    pub chrom: u32,
    pub diag: i64,
    pub support: u32,
}

/// A scored (not yet traced back) alignment.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Hit {
    pub strand: u8,
    pub chrom: u32,
    pub win_start: i64,
    pub w: usize,
    pub score: i32,
    /// absolute exclusive end on the chromosome
    pub end: i64,
}

impl Hit {
    fn approx_start(&self, m: usize) -> i64 {
        self.end - m as i64
    }
}

/// A finished alignment.
#[derive(Clone, Debug)]
pub struct Mapped {
    pub strand: u8,
    pub chrom: u32,
    pub pos: i64,
    pub end: i64,
    pub cigar: Vec<(u32, u8)>,
    pub score: i32,
    pub nm: u32,
    pub md: String,
}

thread_local! {
    static TLS: RefCell<(DpBuf, Vec<u8>)> = RefCell::new((DpBuf::default(), Vec::new()));
    static SEED: RefCell<SeedScratch> = RefCell::new(SeedScratch::default());
}

// ---------------------------------------------------------------- seeding & chaining (minimap2-style)

#[derive(Default)]
struct SeedScratch {
    mins: Vec<Minimizer>,
    anchors: Vec<Anchor>,
    f: Vec<f32>,
    prev: Vec<usize>,
    order: Vec<usize>,
    used: Vec<bool>,
    members: Vec<usize>,
}

/// An anchor: a read minimizer matched to a reference minimizer.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Default)]
struct Anchor {
    strand: u8,
    /// global reference position of the k-mer's last base
    x: i64,
    /// position of the k-mer's last base in the (strand-oriented) read
    y: i32,
}

#[inline]
fn chain_gap_cost(dd: i64, k: i64) -> f32 {
    if dd == 0 {
        0.0
    } else {
        0.01 * k as f32 * dd as f32 + 0.5 * (dd as f32).log2()
    }
}

const GAP_TAB: usize = 128;

/// Pre-computed chaining gap costs (log2 is the hot spot of the chaining DP).
fn gap_table(k: i64) -> &'static [f32; GAP_TAB] {
    use std::sync::OnceLock;
    static TABS: OnceLock<std::sync::Mutex<std::collections::HashMap<i64, &'static [f32; GAP_TAB]>>> = OnceLock::new();
    let m = TABS.get_or_init(Default::default);
    let mut g = m.lock().unwrap();
    g.entry(k)
        .or_insert_with(|| {
            let mut t = [0f32; GAP_TAB];
            for (d, v) in t.iter_mut().enumerate() {
                *v = chain_gap_cost(d as i64, k);
            }
            Box::leak(Box::new(t))
        })
}

/// Collect minimizer anchors, chain them (minimap2 chaining DP) and turn chains into
/// extension candidates sorted by chain score.
pub fn seed_candidates(idx: &Index, p: &Prep, eff: &Effort) -> Vec<Cand> {
    let m = p.len();
    let k = idx.k;
    if m < k {
        return Vec::new();
    }
    SEED.with(|sc| {
        let scr = &mut *sc.borrow_mut();
        let SeedScratch { mins, anchors, f, prev, order, used, members } = scr;
        sketch_vec(&p.seq[0], k, idx.w, mins);
        // two-stage software prefetch: the ~15 lookups of a read are independent,
        // so their cache misses can overlap instead of being paid one after another
        for mz in mins.iter() {
            idx.prefetch_bucket(mz.hash);
        }
        for mz in mins.iter() {
            idx.prefetch_keys(mz.hash);
        }
        anchors.clear();
        let mut high: Vec<(usize, u64)> = Vec::new(); // (count, hash) of over-represented minimizers
        let push_hit = |anchors: &mut Vec<Anchor>, mpos: u32, mstrand: u8, v: u64| {
            let strand = mstrand ^ (v & 1) as u8;
            let y = if strand == 0 { mpos as i32 } else { (m - 1 - (mpos as usize + 1 - k)) as i32 };
            anchors.push(Anchor { strand, x: (v >> 1) as i64, y });
        };
        for mz in mins.iter() {
            let hits = idx.lookup(mz.hash);
            let n = hits.len();
            if n == 0 {
                continue;
            }
            if n > eff.max_occ {
                high.push((n, mz.hash));
                continue;
            }
            match hits {
                Hits::One(v) => push_hit(anchors, mz.pos, mz.strand, v),
                Hits::Many(s) => {
                    for &v in s {
                        push_hit(anchors, mz.pos, mz.strand, v)
                    }
                }
                Hits::None => {}
            }
        }
        // repeat rescue: only over-represented minimizers -> sample the rarest ones
        if anchors.is_empty() && !high.is_empty() {
            high.sort();
            for &(n, h) in high.iter().take(2) {
                if n > eff.rescue_occ {
                    break;
                }
                let mz = mins.iter().find(|x| x.hash == h).copied().unwrap();
                if let Hits::Many(s) = idx.lookup(h) {
                    let take = s.len().min(64);
                    let stride = s.len() / take;
                    let phase = (p.hash as usize) % stride.max(1);
                    for t in 0..take {
                        push_hit(anchors, mz.pos, mz.strand, s[phase + t * stride]);
                    }
                }
            }
        }
        if anchors.is_empty() {
            return Vec::new();
        }
        anchors.sort_unstable();
        anchors.dedup();
        // ---- chaining DP
        let n = anchors.len();
        let kk = k as i64;
        let gap_tab = gap_table(kk);
        f.clear();
        f.resize(n, 0.0);
        prev.clear();
        prev.resize(n, usize::MAX);
        for i in 0..n {
            let ai = anchors[i];
            let mut best = kk as f32;
            let mut bj = usize::MAX;
            let lo = i.saturating_sub(eff.chain_h);
            for j in (lo..i).rev() {
                let aj = anchors[j];
                if aj.strand != ai.strand || ai.x - aj.x > eff.chain_max_dist {
                    break;
                }
                let dy = (ai.y - aj.y) as i64;
                let dx = ai.x - aj.x;
                if dy <= 0 || dx <= 0 {
                    continue;
                }
                let dd = (dx - dy).abs();
                if dd > eff.chain_bw {
                    continue;
                }
                let gc = if (dd as usize) < GAP_TAB { gap_tab[dd as usize] } else { chain_gap_cost(dd, kk) };
                let sc = f[j] + dx.min(dy).min(kk) as f32 - gc;
                if sc > best {
                    best = sc;
                    bj = j;
                }
            }
            f[i] = best;
            prev[i] = bj;
        }
        // ---- backtrack chains, best first
        order.clear();
        order.extend(0..n);
        order.sort_unstable_by(|&a, &b| f[b].partial_cmp(&f[a]).unwrap().then(a.cmp(&b)));
        used.clear();
        used.resize(n, false);
        let mut cands: Vec<Cand> = Vec::new();
        let mut best_score = 0f32;
        for &i in order.iter() {
            if used[i] {
                continue;
            }
            members.clear();
            let mut j = i;
            let mut stop_f = 0f32;
            loop {
                if used[j] {
                    stop_f = f[j];
                    break;
                }
                used[j] = true;
                members.push(j);
                if prev[j] == usize::MAX {
                    break;
                }
                j = prev[j];
            }
            let score = f[i] - stop_f;
            if score < best_score * eff.chain_ratio || score < eff.min_chain_score {
                continue;
            }
            best_score = best_score.max(score);
            let mid = anchors[members[members.len() / 2]];
            let (chrom, cpos) = idx.global_to_chrom(mid.x as u64);
            let diag = cpos as i64 - mid.y as i64;
            cands.push(Cand { strand: mid.strand, chrom, diag, support: score.round() as u32 });
        }
        // merge candidates landing on the same diagonal (within the band)
        let tol = p.w as i64;
        let h = p.hash;
        cands.sort_by(|a, b| {
            b.support.cmp(&a.support).then_with(|| {
                let ka = (a.diag as u64 ^ h).wrapping_mul(0x9E3779B97F4A7C15);
                let kb = (b.diag as u64 ^ h).wrapping_mul(0x9E3779B97F4A7C15);
                ka.cmp(&kb)
            })
        });
        let mut out: Vec<Cand> = Vec::with_capacity(cands.len());
        for c in cands {
            if !out.iter().any(|o| o.strand == c.strand && o.chrom == c.chrom && (o.diag - c.diag).abs() <= tol) {
                out.push(c);
            }
        }
        out
    })
}

// ---------------------------------------------------------------- extension

/// Insert a scored hit, merging duplicates (same strand/chrom/end).
fn push_hit(hits: &mut Vec<Hit>, h: Hit) -> bool {
    for x in hits.iter_mut() {
        if x.strand == h.strand && x.chrom == h.chrom && (x.end - h.end).abs() <= 2 {
            if h.score > x.score {
                *x = h;
            }
            return false;
        }
    }
    hits.push(h);
    true
}

fn best_two(hits: &[Hit]) -> (i32, i32) {
    let mut b = NEG;
    let mut s = NEG;
    for h in hits {
        if h.score > b {
            s = b;
            b = h.score;
        } else if h.score > s {
            s = h.score;
        }
    }
    (b, s)
}

/// CPU extension with bowtie2's `-D` early termination.
pub fn extend_cpu(idx: &Index, cfg: &AlignCfg, p: &Prep, cands: &[Cand], stats: &Stats) -> Vec<Hit> {
    let m = p.len();
    let mut hits: Vec<Hit> = Vec::new();
    let mut fails = 0usize;
    let w = p.w;
    TLS.with(|t| {
        let (buf, win) = &mut *t.borrow_mut();
        for c in cands.iter().take(cfg.effort.max_ext) {
            let ws = c.diag - w as i64;
            idx.fill_window(c.chrom as usize, ws, m + 2 * w, win);
            let s = c.strand as usize;
            let r = match ungapped_fast(&cfg.scoring, &p.seq[s], &p.qual[s], win, w) {
                Some(score) => Some(ScoreHit { score, ref_end: w + m }),
                None => {
                    stats.dp_jobs.fetch_add(1, Ordering::Relaxed);
                    dp_score(&cfg.scoring, &p.seq[s], &p.qual[s], win, w, buf)
                }
            };
            let mut improved = false;
            if let Some(ScoreHit { score, ref_end }) = r {
                if score >= p.minsc {
                    let (b, sb) = best_two(&hits);
                    let h = Hit { strand: c.strand, chrom: c.chrom, win_start: ws, w, score, end: ws + ref_end as i64 };
                    if push_hit(&mut hits, h) && (score > b || score > sb) {
                        improved = true;
                    }
                }
            }
            if improved {
                fails = 0;
            } else {
                fails += 1;
                if fails >= cfg.effort.max_fail {
                    break;
                }
            }
        }
    });
    hits.sort_by(|a, b| b.score.cmp(&a.score).then(a.end.cmp(&b.end)));
    hits
}

/// Convert raw GPU/CPU batch scores into per-read hit lists.
pub fn hits_from_scores(p: &Prep, cands: &[Cand], scores: &[Option<ScoreHit>]) -> Vec<Hit> {
    let mut hits = Vec::new();
    for (c, r) in cands.iter().zip(scores) {
        if let Some(ScoreHit { score, ref_end }) = r {
            if *score >= p.minsc {
                let ws = c.diag - p.w as i64;
                push_hit(&mut hits, Hit { strand: c.strand, chrom: c.chrom, win_start: ws, w: p.w, score: *score, end: ws + *ref_end as i64 });
            }
        }
    }
    hits.sort_by(|a, b| b.score.cmp(&a.score).then(a.end.cmp(&b.end)));
    hits
}

/// Traceback a hit into a full alignment.
pub fn finish(idx: &Index, cfg: &AlignCfg, p: &Prep, h: &Hit) -> Option<Mapped> {
    let m = p.len();
    TLS.with(|t| {
        let (buf, win) = &mut *t.borrow_mut();
        idx.fill_window(h.chrom as usize, h.win_start, m + 2 * h.w, win);
        let s = h.strand as usize;
        let fast = if h.w == p.w { ungapped_fast(&cfg.scoring, &p.seq[s], &p.qual[s], win, h.w) } else { None };
        let a = match fast {
            Some(score) => Aln { score, ref_start: h.w, ref_end: h.w + m, read_start: 0, read_end: m, cigar: vec![(m as u32, b'M')] },
            None => dp_align(&cfg.scoring, &p.seq[s], &p.qual[s], win, h.w, buf)?,
        };
        let (nm, md) = nm_md(&a, &p.seq[s], win);
        Some(Mapped {
            strand: h.strand,
            chrom: h.chrom,
            pos: h.win_start + a.ref_start as i64,
            end: h.win_start + a.ref_end as i64,
            cigar: a.cigar,
            score: a.score,
            nm,
            md,
        })
    })
}

// ---------------------------------------------------------------- MAPQ (bowtie2 V2 model)

pub fn mapq(perfect: i32, minsc: i32, best: i32, secbest: Option<i32>) -> u8 {
    let diff = ((perfect - minsc).max(1)) as f64;
    let best_over = (best - minsc) as f64;
    match secbest {
        None => {
            if best_over >= diff * 0.8 {
                42
            } else if best_over >= diff * 0.7 {
                40
            } else if best_over >= diff * 0.6 {
                24
            } else if best_over >= diff * 0.5 {
                23
            } else if best_over >= diff * 0.4 {
                8
            } else if best_over >= diff * 0.3 {
                3
            } else {
                0
            }
        }
        Some(sec) => {
            let bestdiff = ((best.abs() - sec.abs()).abs()) as f64;
            let top = best_over >= diff;
            if bestdiff >= diff {
                if top { 39 } else { 33 }
            } else if bestdiff >= diff * 0.9 {
                if top { 38 } else { 27 }
            } else if bestdiff >= diff * 0.8 {
                if top { 37 } else { 26 }
            } else if bestdiff >= diff * 0.7 {
                if top { 36 } else { 25 }
            } else if bestdiff >= diff * 0.6 {
                if top { 35 } else { 21 }
            } else if bestdiff >= diff * 0.5 {
                if top { 34 } else if best_over >= diff * 0.84 { 25 } else if best_over >= diff * 0.68 { 16 } else { 5 }
            } else if bestdiff >= diff * 0.4 {
                if top { 33 } else if best_over >= diff * 0.84 { 21 } else if best_over >= diff * 0.68 { 14 } else { 4 }
            } else if bestdiff >= diff * 0.3 {
                if top { 32 } else if best_over >= diff * 0.88 { 18 } else if best_over >= diff * 0.67 { 15 } else { 3 }
            } else if bestdiff >= diff * 0.2 {
                if top { 31 } else if best_over >= diff * 0.88 { 17 } else if best_over >= diff * 0.67 { 11 } else { 0 }
            } else if bestdiff >= diff * 0.1 {
                if top { 30 } else if best_over >= diff * 0.88 { 12 } else if best_over >= diff * 0.67 { 7 } else { 0 }
            } else if bestdiff > 0.0 {
                if best_over >= diff * 0.67 { 6 } else { 2 }
            } else if best_over >= diff * 0.67 {
                1
            } else {
                0
            }
        }
    }
}

fn secbest_of(hits: &[Hit]) -> Option<i32> {
    hits.get(1).map(|h| h.score)
}

/// Pick the reported hit among equally good best hits (deterministic pseudo-random).
fn pick_best(hits: &[Hit], hash: u64) -> usize {
    let b = hits[0].score;
    let n = hits.iter().take_while(|h| h.score == b).count();
    (hash % n as u64) as usize
}

// ---------------------------------------------------------------- SAM record helpers

fn base_rec(r: &Read, cfg: &AlignCfg) -> SamRec {
    let mut rec = SamRec {
        name: r.name.clone(),
        flag: 4,
        ref_id: -1,
        pos: -1,
        mapq: 0,
        cigar: Vec::new(),
        mate_ref_id: -1,
        mate_pos: -1,
        tlen: 0,
        seq: r.seq.clone(),
        qual: r.qual.clone(),
        tags: Vec::new(),
    };
    if let Some(rg) = &cfg.read_group {
        rec.tags.push((*b"RG", TagVal::Str(rg.clone())));
    }
    rec
}

fn fill_mapped(rec: &mut SamRec, r: &Read, m: &Mapped, mq: u8, xs: Option<i32>) {
    rec.flag &= !4;
    rec.ref_id = m.chrom as i32;
    rec.pos = m.pos;
    rec.mapq = mq;
    rec.cigar = m.cigar.clone();
    if m.strand == 1 {
        rec.flag |= 0x10;
        rec.seq = revcomp_ascii(&r.seq);
        rec.qual = r.qual.iter().rev().copied().collect();
    }
    let mut tags = vec![(*b"AS", TagVal::Int(m.score as i64))];
    if let Some(x) = xs {
        tags.push((*b"XS", TagVal::Int(x as i64)));
    }
    tags.push((*b"NM", TagVal::Int(m.nm as i64)));
    tags.push((*b"MD", TagVal::Str(m.md.clone())));
    rec.tags.splice(0..0, tags);
}

// ---------------------------------------------------------------- unpaired

pub fn report_unpaired(idx: &Index, cfg: &AlignCfg, r: &Read, p: &Prep, hits: &[Hit], stats: &Stats) -> Option<SamRec> {
    inc(&stats.reads);
    let mut rec = base_rec(r, cfg);
    let mapped = if hits.is_empty() {
        None
    } else {
        let bi = pick_best(hits, p.hash);
        finish(idx, cfg, p, &hits[bi]).filter(|m| m.score >= p.minsc)
    };
    match mapped {
        None => {
            inc(&stats.unp_0);
            rec.tags.push((*b"YT", TagVal::Str("UU".into())));
            if cfg.no_unal {
                return None;
            }
        }
        Some(m) => {
            let sec = secbest_of(hits);
            if sec.is_some() {
                inc(&stats.unp_multi);
            } else {
                inc(&stats.unp_1);
            }
            let mq = mapq(p.perfect, p.minsc, m.score, sec);
            fill_mapped(&mut rec, r, &m, mq, sec);
            rec.tags.push((*b"YT", TagVal::Str("UU".into())));
        }
    }
    Some(rec)
}

// ---------------------------------------------------------------- paired

fn concordant(cfg: &PairCfg, a: (u8, u32, i64, i64), b: (u8, u32, i64, i64)) -> Option<i64> {
    // a = mate1, b = mate2 : (strand, chrom, start, end)
    if a.1 != b.1 {
        return None;
    }
    let ok = match cfg.orient {
        Orientation::FR | Orientation::RF => {
            if a.0 == b.0 {
                false
            } else {
                let (plus, minus) = if a.0 == 0 { (a, b) } else { (b, a) };
                if cfg.orient == Orientation::FR {
                    plus.2 <= minus.2 && plus.3 <= minus.3 + 2
                } else {
                    minus.2 <= plus.2 && minus.3 <= plus.3 + 2
                }
            }
        }
        Orientation::FF => a.0 == b.0 && if a.0 == 0 { a.2 <= b.2 } else { b.2 <= a.2 },
    };
    if !ok {
        return None;
    }
    let frag = a.3.max(b.3) - a.2.min(b.2);
    if frag < cfg.minins || frag > cfg.maxins {
        return None;
    }
    Some(frag)
}

/// Mate rescue: align `p` (the other mate) in the window implied by `anchor`.
fn rescue(idx: &Index, cfg: &AlignCfg, anchor: &Hit, anchor_len: usize, p: &Prep, stats: &Stats) -> Option<Hit> {
    let m = p.len();
    let maxins = cfg.pair.maxins;
    if maxins as usize <= m {
        return None;
    }
    let a_start = anchor.approx_start(anchor_len);
    let a_end = anchor.end;
    // strand of the other mate and window [lo, hi)
    let (strand, lo) = match (cfg.pair.orient, anchor.strand) {
        (Orientation::FR, 0) | (Orientation::RF, 1) => (1u8, a_start),
        (Orientation::FR, _) | (Orientation::RF, _) => (0u8, a_end - maxins),
        (Orientation::FF, _) => return None,
    };
    let w = (maxins as usize - m) / 2 + 1;
    let ws = lo;
    let chrom = anchor.chrom;
    stats.dp_jobs.fetch_add(1, Ordering::Relaxed);
    TLS.with(|t| {
        let (buf, win) = &mut *t.borrow_mut();
        idx.fill_window(chrom as usize, ws, m + 2 * w, win);
        let s = strand as usize;
        let r = dp_score(&cfg.scoring, &p.seq[s], &p.qual[s], win, w, buf)?;
        if r.score < p.minsc {
            return None;
        }
        Some(Hit { strand, chrom, win_start: ws, w, score: r.score, end: ws + r.ref_end as i64 })
    })
}

pub fn report_paired(
    idx: &Index,
    cfg: &AlignCfg,
    r1: &Read,
    r2: &Read,
    p1: &Prep,
    p2: &Prep,
    mut h1: Vec<Hit>,
    mut h2: Vec<Hit>,
    stats: &Stats,
) -> Vec<SamRec> {
    inc(&stats.pairs);
    let (m1, m2) = (p1.len(), p2.len());
    let k = cfg.pair_top;
    let key = |h: &Hit, m: usize| (h.strand, h.chrom, h.approx_start(m), h.end);
    // ---- concordant search
    let find_pairs = |h1: &[Hit], h2: &[Hit]| -> Vec<(i32, usize, usize)> {
        let mut v = Vec::new();
        for (i, a) in h1.iter().take(k).enumerate() {
            for (j, b) in h2.iter().take(k).enumerate() {
                if concordant(&cfg.pair, key(a, m1), key(b, m2)).is_some() {
                    v.push((a.score + b.score, i, j));
                }
            }
        }
        v.sort_by_key(|x| std::cmp::Reverse(x.0));
        v
    };
    let mut pairs = find_pairs(&h1, &h2);
    if pairs.is_empty() {
        // mate rescue from the best anchors of each mate
        let mut added = false;
        let anchors1: Vec<Hit> = h1.iter().take(2).copied().collect();
        for a in &anchors1 {
            if let Some(rh) = rescue(idx, cfg, a, m1, p2, stats) {
                added |= push_hit(&mut h2, rh);
            }
        }
        let anchors2: Vec<Hit> = h2.iter().take(2).copied().collect();
        for a in &anchors2 {
            if let Some(rh) = rescue(idx, cfg, a, m2, p1, stats) {
                added |= push_hit(&mut h1, rh);
            }
        }
        h1.sort_by(|a, b| b.score.cmp(&a.score).then(a.end.cmp(&b.end)));
        h2.sort_by(|a, b| b.score.cmp(&a.score).then(a.end.cmp(&b.end)));
        if added {
            pairs = find_pairs(&h1, &h2);
        }
    }

    let mut rec1 = base_rec(r1, cfg);
    let mut rec2 = base_rec(r2, cfg);
    rec1.flag |= 0x1 | 0x40;
    rec2.flag |= 0x1 | 0x80;

    let mut done_concordant = false;
    if !pairs.is_empty() {
        let bsum = pairs[0].0;
        let nbest = pairs.iter().take_while(|x| x.0 == bsum).count();
        let pick = (p1.hash ^ p2.hash.rotate_left(17)) as usize % nbest;
        let (_, bi, bj) = pairs[pick];
        let a = finish(idx, cfg, p1, &h1[bi]);
        let b = finish(idx, cfg, p2, &h2[bj]);
        if let (Some(a), Some(b)) = (a, b) {
            if a.score >= p1.minsc && b.score >= p2.minsc {
                done_concordant = true;
                let sec1 = pairs.iter().filter(|x| x.1 != bi).map(|x| x.0).next();
                let sec2 = pairs.iter().filter(|x| x.2 != bj).map(|x| x.0).next();
                let any_sec = pairs.len() > 1;
                if any_sec {
                    inc(&stats.conc_multi);
                } else {
                    inc(&stats.conc_1);
                }
                let per = p1.perfect + p2.perfect;
                let mn = p1.minsc + p2.minsc;
                let xs1 = h1.iter().filter(|h| **h != h1[bi]).map(|h| h.score).next();
                let xs2 = h2.iter().filter(|h| **h != h2[bj]).map(|h| h.score).next();
                // Pairing can only disambiguate a repetitive mate if the other mate is
                // itself confidently placed: cap the pair MAPQ by the best unpaired MAPQ.
                let u1 = mapq(p1.perfect, p1.minsc, a.score, xs1);
                let u2 = mapq(p2.perfect, p2.minsc, b.score, xs2);
                let cap = u1.max(u2);
                let mq1 = mapq(per, mn, a.score + b.score, sec1).min(cap.max(u1));
                let mq2 = mapq(per, mn, a.score + b.score, sec2).min(cap.max(u2));
                fill_mapped(&mut rec1, r1, &a, mq1, xs1);
                fill_mapped(&mut rec2, r2, &b, mq2, xs2);
                rec1.flag |= 0x2;
                rec2.flag |= 0x2;
                set_mates(&mut rec1, &mut rec2, Some(&a), Some(&b));
                rec1.tags.push((*b"YS", TagVal::Int(b.score as i64)));
                rec2.tags.push((*b"YS", TagVal::Int(a.score as i64)));
                rec1.tags.push((*b"YT", TagVal::Str("CP".into())));
                rec2.tags.push((*b"YT", TagVal::Str("CP".into())));
            }
        }
    }
    if !done_concordant {
        inc(&stats.conc_0);
        let a = if h1.is_empty() { None } else { finish(idx, cfg, p1, &h1[pick_best(&h1, p1.hash)]).filter(|m| m.score >= p1.minsc) };
        let b = if h2.is_empty() { None } else { finish(idx, cfg, p2, &h2[pick_best(&h2, p2.hash)]).filter(|m| m.score >= p2.minsc) };
        let s1 = secbest_of(&h1);
        let s2 = secbest_of(&h2);
        let discordant = !cfg.pair.no_discordant && a.is_some() && b.is_some() && s1.is_none() && s2.is_none();
        if discordant {
            inc(&stats.discordant);
        } else {
            for (mm, s) in [(&a, s1), (&b, s2)] {
                match (mm, s) {
                    (None, _) => inc(&stats.mates_0),
                    (Some(_), None) => inc(&stats.mates_1),
                    (Some(_), Some(_)) => inc(&stats.mates_multi),
                }
            }
        }
        let yt = if discordant { "DP" } else { "UP" };
        let report = discordant || !cfg.pair.no_mixed;
        if report {
            if let Some(a) = &a {
                fill_mapped(&mut rec1, r1, a, mapq(p1.perfect, p1.minsc, a.score, s1), s1);
            }
            if let Some(b) = &b {
                fill_mapped(&mut rec2, r2, b, mapq(p2.perfect, p2.minsc, b.score, s2), s2);
            }
            set_mates(&mut rec1, &mut rec2, a.as_ref(), b.as_ref());
            if let Some(b) = &b {
                rec1.tags.push((*b"YS", TagVal::Int(b.score as i64)));
            }
            if let Some(a) = &a {
                rec2.tags.push((*b"YS", TagVal::Int(a.score as i64)));
            }
        } else {
            set_mates(&mut rec1, &mut rec2, None, None);
        }
        rec1.tags.push((*b"YT", TagVal::Str(yt.into())));
        rec2.tags.push((*b"YT", TagVal::Str(yt.into())));
        if cfg.no_unal && a.is_none() && b.is_none() {
            return Vec::new();
        }
    }
    vec![rec1, rec2]
}

fn set_mates(r1: &mut SamRec, r2: &mut SamRec, a: Option<&Mapped>, b: Option<&Mapped>) {
    match (a, b) {
        (Some(a), Some(b)) => {
            r1.mate_ref_id = r2.ref_id;
            r1.mate_pos = r2.pos;
            r2.mate_ref_id = r1.ref_id;
            r2.mate_pos = r1.pos;
            if b.strand == 1 {
                r1.flag |= 0x20;
            }
            if a.strand == 1 {
                r2.flag |= 0x20;
            }
            if a.chrom == b.chrom {
                let left = a.pos.min(b.pos);
                let right = a.end.max(b.end);
                let t = right - left;
                if a.pos < b.pos || (a.pos == b.pos && a.strand == 0) {
                    r1.tlen = t;
                    r2.tlen = -t;
                } else {
                    r1.tlen = -t;
                    r2.tlen = t;
                }
            }
        }
        (Some(a), None) => {
            r2.ref_id = r1.ref_id;
            r2.pos = r1.pos;
            r1.mate_ref_id = r1.ref_id;
            r1.mate_pos = r1.pos;
            r2.mate_ref_id = r1.ref_id;
            r2.mate_pos = r1.pos;
            r1.flag |= 0x8;
            if a.strand == 1 {
                r2.flag |= 0x20;
            }
        }
        (None, Some(b)) => {
            r1.ref_id = r2.ref_id;
            r1.pos = r2.pos;
            r1.mate_ref_id = r2.ref_id;
            r1.mate_pos = r2.pos;
            r2.mate_ref_id = r2.ref_id;
            r2.mate_pos = r2.pos;
            r2.flag |= 0x8;
            if b.strand == 1 {
                r1.flag |= 0x20;
            }
        }
        (None, None) => {
            r1.flag |= 0x8;
            r2.flag |= 0x8;
        }
    }
}

// ---------------------------------------------------------------- batch drivers

/// Optional batch DP backend (GPU). Returns one result per (prep, cand) job.
pub trait DpBackend: Send + Sync {
    fn name(&self) -> String;
    fn score_batch(&self, idx: &Index, cfg: &AlignCfg, jobs: &[(&Prep, &[Cand])]) -> anyhow::Result<Vec<Vec<Option<ScoreHit>>>>;
}

fn extend_all(
    idx: &Index,
    cfg: &AlignCfg,
    preps: &[Prep],
    cands: &[Vec<Cand>],
    backend: Option<&dyn DpBackend>,
    stats: &Stats,
) -> Vec<Vec<Hit>> {
    if let Some(be) = backend {
        // ungapped fast path on the CPU; only the remaining candidates go to the device
        // (all candidates, fast-path results, candidates left for the device)
        type Split = (Vec<Cand>, Vec<Option<ScoreHit>>, Vec<Cand>);
        let split: Vec<Split> = preps
            .par_iter()
            .zip(cands.par_iter())
            .map(|(p, c)| {
                let c = &c[..c.len().min(cfg.effort.max_ext)];
                let mut fast = Vec::with_capacity(c.len());
                let mut pending = Vec::new();
                TLS.with(|t| {
                    let (_, win) = &mut *t.borrow_mut();
                    for x in c {
                        idx.fill_window(x.chrom as usize, x.diag - p.w as i64, p.len() + 2 * p.w, win);
                        let s = x.strand as usize;
                        match ungapped_fast(&cfg.scoring, &p.seq[s], &p.qual[s], win, p.w) {
                            Some(score) => fast.push(Some(ScoreHit { score, ref_end: p.w + p.len() })),
                            None => {
                                fast.push(None);
                                pending.push(*x);
                            }
                        }
                    }
                });
                (c.to_vec(), fast, pending)
            })
            .collect();
        let jobs: Vec<(&Prep, &[Cand])> = preps.iter().zip(&split).map(|(p, s)| (p, &s.2[..])).collect();
        match be.score_batch(idx, cfg, &jobs) {
            Ok(scores) => {
                let n: usize = jobs.iter().map(|j| j.1.len()).sum();
                stats.dp_jobs.fetch_add(n as u64, Ordering::Relaxed);
                return split
                    .par_iter()
                    .zip(scores.into_par_iter())
                    .zip(preps.par_iter())
                    .map(|(((all, fast, _), dev), p)| {
                        let mut dev = dev.into_iter();
                        let merged: Vec<Option<ScoreHit>> =
                            fast.iter().map(|f| if f.is_some() { f.clone() } else { dev.next().flatten() }).collect();
                        hits_from_scores(p, all, &merged)
                    })
                    .collect();
            }
            Err(e) => log::warn!("GPU backend failed ({e}); falling back to CPU for this batch"),
        }
    }
    preps.par_iter().zip(cands.par_iter()).map(|(p, c)| extend_cpu(idx, cfg, p, c, stats)).collect()
}

pub fn align_unpaired_batch(
    idx: &Index,
    cfg: &AlignCfg,
    reads: &[Read],
    backend: Option<&dyn DpBackend>,
    stats: &Stats,
) -> Vec<SamRec> {
    let preps: Vec<Prep> = reads.par_iter().map(|r| Prep::new(r, cfg)).collect();
    let cands: Vec<Vec<Cand>> = preps.par_iter().map(|p| seed_candidates(idx, p, &cfg.effort)).collect();
    let hits = extend_all(idx, cfg, &preps, &cands, backend, stats);
    reads
        .par_iter()
        .zip(preps.par_iter())
        .zip(hits.par_iter())
        .filter_map(|((r, p), h)| report_unpaired(idx, cfg, r, p, h, stats))
        .collect()
}

/// Align a batch of pairs. When the configuration asks for it, the library model
/// (orientation, fragment range) is first inferred from this batch and returned so
/// that the caller can reuse it for the following batches.
pub fn align_paired_batch(
    idx: &Index,
    cfg: &AlignCfg,
    pairs: &[(Read, Read)],
    backend: Option<&dyn DpBackend>,
    stats: &Stats,
) -> (Vec<SamRec>, Option<PairModel>) {
    // mates interleaved: 2i = mate1, 2i+1 = mate2
    let preps: Vec<Prep> = pairs
        .par_iter()
        .flat_map_iter(|(a, b)| [Prep::new(a, cfg), Prep::new(b, cfg)])
        .collect();
    let cands: Vec<Vec<Cand>> = preps.par_iter().map(|p| seed_candidates(idx, p, &cfg.effort)).collect();
    let mut hits = extend_all(idx, cfg, &preps, &cands, backend, stats);
    let mut hp: Vec<(Vec<Hit>, Vec<Hit>)> = Vec::with_capacity(pairs.len());
    let mut it = hits.drain(..);
    while let (Some(a), Some(b)) = (it.next(), it.next()) {
        hp.push((a, b));
    }
    drop(it);
    let mut model = None;
    let local_cfg;
    let cfg = if cfg.pair.auto_insert || cfg.pair.auto_orient {
        let m1: Vec<usize> = preps.iter().step_by(2).map(|p| p.len()).collect();
        let m2: Vec<usize> = preps.iter().skip(1).step_by(2).map(|p| p.len()).collect();
        match estimate_pair_model(&cfg.pair, &hp, &m1, &m2) {
            Some(pm) => {
                let mut c = cfg.clone();
                c.pair.orient = pm.orient;
                c.pair.minins = pm.minins;
                c.pair.maxins = pm.maxins;
                c.pair.auto_insert = false;
                c.pair.auto_orient = false;
                model = Some(pm);
                local_cfg = c;
                &local_cfg
            }
            None => cfg,
        }
    } else {
        cfg
    };
    let recs = pairs
        .par_iter()
        .zip(preps.par_chunks(2))
        .zip(hp.into_par_iter())
        .flat_map_iter(|(((r1, r2), pp), (h1, h2))| report_paired(idx, cfg, r1, r2, &pp[0], &pp[1], h1, h2, stats))
        .collect();
    (recs, model)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn mapq_table() {
        assert_eq!(mapq(0, -60, 0, None), 42);
        assert_eq!(mapq(0, -60, 0, Some(0)), 1);
        assert_eq!(mapq(0, -60, -6, Some(-60)), 27);
        assert_eq!(mapq(0, -60, 0, Some(-60)), 39);
    }
}
