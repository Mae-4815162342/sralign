//! Banded affine-gap dynamic programming (Gotoh), end-to-end (semi-global: whole read,
//! free reference ends) or local (Smith-Waterman), with bowtie2 scoring semantics.
//!
//! The band follows the diagonal suggested by the seeds: the reference window has
//! length `m + 2w` and cell (i, j) is computed only when `j - i` is in `[0, 2w]`.
//! `dp_score` is the score-only kernel (mirrored 1:1 by the CUDA kernel in
//! `gpu/kernels.cu`), `dp_align` additionally records traceback bits.

use crate::alphabet::{N, OOB};
use crate::scoring::Scoring;

pub const NEG: i32 = i32::MIN / 4;
const OOB_PEN: i32 = 10_000;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ScoreHit {
    pub score: i32,
    /// exclusive end of the alignment in window coordinates
    pub ref_end: usize,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Aln {
    pub score: i32,
    pub ref_start: usize,
    pub ref_end: usize,
    pub read_start: usize,
    pub read_end: usize,
    /// CIGAR as (length, op) with op in b"MIDS"
    pub cigar: Vec<(u32, u8)>,
}

#[derive(Default)]
pub struct DpBuf {
    h_prev: Vec<i32>,
    h_cur: Vec<i32>,
    f_prev: Vec<i32>,
    f_cur: Vec<i32>,
    pen: Vec<i32>,
    tb: Vec<u8>,
}

#[inline(always)]
pub fn subst(sc: &Scoring, r: u8, g: u8, mm: i32) -> i32 {
    if g == OOB {
        -OOB_PEN
    } else if r >= N || g >= N {
        -sc.np
    } else if r == g {
        sc.ma
    } else {
        -mm
    }
}

/// Core DP. When `tb` is Some, traceback bits are stored per cell.
#[inline(always)]
fn run<const TB: bool>(
    sc: &Scoring,
    read: &[u8],
    qual: &[u8],
    refw: &[u8],
    w: usize,
    buf: &mut DpBuf,
) -> Option<(i32, usize, usize)> {
    let m = read.len();
    let bw = 2 * w + 1;
    if m == 0 || refw.len() < m + 2 * w {
        return None;
    }
    let local = sc.local;
    let gbar = sc.gbar as usize;
    let rdg_oe = sc.rdg_open + sc.rdg_ext;
    let rfg_oe = sc.rfg_open + sc.rfg_ext;
    buf.pen.clear();
    buf.pen.extend(qual.iter().map(|&q| sc.mm_pen(q)));
    for v in [&mut buf.h_prev, &mut buf.h_cur, &mut buf.f_prev, &mut buf.f_cur] {
        v.clear();
        v.resize(bw, NEG);
    }
    if TB {
        buf.tb.clear();
        buf.tb.resize((m + 1) * bw, 0);
    }
    // row 0: free start anywhere in the band
    for k in 0..bw {
        buf.h_prev[k] = 0;
    }
    let mut best = NEG;
    let mut best_i = 0usize;
    let mut best_k = 0usize;
    let mut prof = [0i32; 6];
    for i in 1..=m {
        let rc = read[i - 1];
        let mm = buf.pen[i - 1];
        // substitution profile of this read base against every reference code
        for (g, v) in prof.iter_mut().enumerate().take(4) {
            *v = if rc >= N { -sc.np } else if rc as usize == g { sc.ma } else { -mm };
        }
        prof[4] = -sc.np;
        prof[5] = -OOB_PEN;
        let e_ok = i >= gbar && i + gbar <= m;
        let f_ok = i - 1 >= gbar && i - 1 + gbar < m;
        let rrow = &refw[i - 1..i - 1 + bw];
        let hp = &buf.h_prev[..bw];
        let fp = &buf.f_prev[..bw];
        let hc = &mut buf.h_cur[..bw];
        let fc = &mut buf.f_cur[..bw];
        let mut e = NEG;
        let mut h_left = NEG;
        for k in 0..bw {
            let diag = hp[k] + prof[rrow[k] as usize];
            let mut tbv = 0u8;
            if e_ok && k > 0 {
                let open = h_left - rdg_oe;
                let ext = e - sc.rdg_ext;
                if TB && ext > open {
                    tbv |= 4;
                }
                e = ext.max(open);
            } else {
                e = NEG;
            }
            let f = if f_ok && k + 1 < bw {
                let open = hp[k + 1] - rfg_oe;
                let ext = fp[k + 1] - sc.rfg_ext;
                if TB && ext > open {
                    tbv |= 8;
                }
                ext.max(open)
            } else {
                NEG
            };
            let mut h;
            if TB {
                h = diag;
                let mut src = 0u8;
                if e > h {
                    h = e;
                    src = 1;
                }
                if f > h {
                    h = f;
                    src = 2;
                }
                if local && h <= 0 {
                    h = 0;
                    src = 3;
                }
                buf.tb[i * bw + k] = tbv | src;
            } else {
                h = diag.max(e).max(f);
                if local {
                    h = h.max(0);
                }
            }
            h = h.max(NEG);
            hc[k] = h;
            fc[k] = f;
            h_left = h;
            if local && h > best {
                best = h;
                best_i = i;
                best_k = k;
            }
        }
        std::mem::swap(&mut buf.h_prev, &mut buf.h_cur);
        std::mem::swap(&mut buf.f_prev, &mut buf.f_cur);
    }
    if !local {
        for k in 0..bw {
            if buf.h_prev[k] > best {
                best = buf.h_prev[k];
                best_k = k;
            }
        }
        best_i = m;
    }
    if best <= NEG / 2 {
        return None;
    }
    Some((best, best_i, best_k))
}

/// Ungapped alignment of the read on the seed diagonal (read base i against window
/// position w + i). Returns the score when no gapped alignment can beat it: in
/// end-to-end mode when the total penalty is below the cheapest possible gap, in
/// local mode only for perfect matches. This skips the DP for most reads.
pub fn ungapped_fast(sc: &Scoring, read: &[u8], qual: &[u8], refw: &[u8], w: usize) -> Option<i32> {
    let m = read.len();
    if refw.len() < w + m {
        return None;
    }
    let perfect = sc.ma * m as i32;
    let min_gap = (sc.rdg_open + sc.rdg_ext).min(sc.rfg_open + sc.rfg_ext);
    let limit = if sc.local { 0 } else { min_gap - 1 };
    let mut s = 0i32;
    for i in 0..m {
        let g = refw[w + i];
        if g == OOB {
            return None;
        }
        s += subst(sc, read[i], g, sc.mm_pen(qual[i]));
        if perfect - s > limit {
            return None;
        }
    }
    Some(s)
}

/// Score-only banded DP. Returns best score and its reference end (window coords).
pub fn dp_score(sc: &Scoring, read: &[u8], qual: &[u8], refw: &[u8], w: usize, buf: &mut DpBuf) -> Option<ScoreHit> {
    run::<false>(sc, read, qual, refw, w, buf).map(|(s, i, k)| ScoreHit { score: s, ref_end: i + k })
}

/// Full alignment with traceback.
pub fn dp_align(sc: &Scoring, read: &[u8], qual: &[u8], refw: &[u8], w: usize, buf: &mut DpBuf) -> Option<Aln> {
    let (score, bi, bk) = run::<true>(sc, read, qual, refw, w, buf)?;
    let bw = 2 * w + 1;
    let m = read.len();
    let mut ops: Vec<u8> = Vec::with_capacity(m + 16);
    let (mut i, mut k) = (bi, bk);
    let mut state = 0u8; // 0=H 1=E 2=F
    while i > 0 {
        let t = buf.tb[i * bw + k];
        match state {
            0 => match t & 3 {
                0 => {
                    ops.push(b'M');
                    i -= 1;
                }
                1 => state = 1,
                2 => state = 2,
                _ => break,
            },
            1 => {
                ops.push(b'D');
                if t & 4 == 0 {
                    state = 0;
                }
                k -= 1;
            }
            _ => {
                ops.push(b'I');
                if t & 8 == 0 {
                    state = 0;
                }
                i -= 1;
                k += 1;
            }
        }
    }
    let read_start = i;
    let ref_start = i + k;
    let ref_end = bi + bk;
    ops.reverse();
    let mut cigar: Vec<(u32, u8)> = Vec::new();
    if read_start > 0 {
        cigar.push((read_start as u32, b'S'));
    }
    for op in ops {
        match cigar.last_mut() {
            Some((l, o)) if *o == op => *l += 1,
            _ => cigar.push((1, op)),
        }
    }
    if bi < m {
        cigar.push(((m - bi) as u32, b'S'));
    }
    Some(Aln { score, ref_start, ref_end, read_start, read_end: bi, cigar })
}

/// Compute NM and MD tags for an alignment against its reference window.
pub fn nm_md(aln: &Aln, read: &[u8], refw: &[u8]) -> (u32, String) {
    let mut nm = 0u32;
    let mut md = String::new();
    let mut run = 0u32;
    let (mut ri, mut gj) = (aln.read_start, aln.ref_start);
    let dec = |c: u8| crate::alphabet::DEC[c.min(5) as usize] as char;
    for &(l, op) in &aln.cigar {
        match op {
            b'M' => {
                for _ in 0..l {
                    let (r, g) = (read[ri], refw[gj]);
                    if r == g && r < N {
                        run += 1;
                    } else {
                        nm += 1;
                        md.push_str(&run.to_string());
                        md.push(dec(g));
                        run = 0;
                    }
                    ri += 1;
                    gj += 1;
                }
            }
            b'I' => {
                nm += l;
                ri += l as usize;
            }
            b'D' => {
                nm += l;
                md.push_str(&run.to_string());
                md.push('^');
                for _ in 0..l {
                    md.push(dec(refw[gj]));
                    gj += 1;
                }
                run = 0;
            }
            _ => {}
        }
    }
    md.push_str(&run.to_string());
    (nm, md)
}

/// Re-score an alignment from its CIGAR (used in tests to validate traceback).
pub fn rescore(sc: &Scoring, aln: &Aln, read: &[u8], qual: &[u8], refw: &[u8]) -> i32 {
    let (mut ri, mut gj) = (aln.read_start, aln.ref_start);
    let mut s = 0;
    for &(l, op) in &aln.cigar {
        match op {
            b'M' => {
                for _ in 0..l {
                    s += subst(sc, read[ri], refw[gj], sc.mm_pen(qual[ri]));
                    ri += 1;
                    gj += 1;
                }
            }
            b'I' => {
                s -= sc.rfg_open + sc.rfg_ext * l as i32;
                ri += l as usize;
            }
            b'D' => {
                s -= sc.rdg_open + sc.rdg_ext * l as i32;
                gj += l as usize;
            }
            _ => {}
        }
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::alphabet::encode_into;

    fn enc(s: &str) -> Vec<u8> {
        let mut v = Vec::new();
        encode_into(s.as_bytes(), &mut v);
        v
    }

    #[test]
    fn exact_and_mismatch() {
        let sc = Scoring::new(false);
        let read = enc("ACGTACGTTGCAACGTAGCTAGCTAGGATC");
        let q = vec![40u8; read.len()];
        let w = 5;
        let refw = enc(&format!("TTTTT{}GGGGG", "ACGTACGTTGCAACGTAGCTAGCTAGGATC"));
        let mut b = DpBuf::default();
        let a = dp_align(&sc, &read, &q, &refw, w, &mut b).unwrap();
        assert_eq!(a.score, 0);
        assert_eq!(a.ref_start, 5);
        assert_eq!(a.cigar, vec![(30, b'M')]);
        let mut refm = refw.clone();
        refm[10] = (refm[10] + 1) % 4;
        let a = dp_align(&sc, &read, &q, &refm, w, &mut b).unwrap();
        assert_eq!(a.score, -6);
        let (nm, _md) = nm_md(&a, &read, &refm);
        assert_eq!(nm, 1);
    }

    #[test]
    fn indels() {
        let sc = Scoring::new(false);
        let core = "ACGTACGTTGCAACGTAGCTAGCTAGGATCCGATCGATTACGGATCAGT";
        let read = enc(core);
        let q = vec![40u8; read.len()];
        // deletion of 2 bases from the read => reference has 2 extra
        let refcore = format!("{}TT{}", &core[..20], &core[20..]);
        let w = 6;
        let mut refs = format!("GGGGGG{}", refcore);
        while refs.len() < read.len() + 2 * w {
            refs.push('C');
        }
        let refw = enc(&refs);
        let mut b = DpBuf::default();
        let a = dp_align(&sc, &read, &q, &refw, w, &mut b).unwrap();
        assert_eq!(a.score, -11);
        // gap placement is ambiguous (TT next to T): leftmost placement is reported
        assert_eq!(a.cigar, vec![(19, b'M'), (2, b'D'), (30, b'M')]);
        assert_eq!(rescore(&sc, &a, &read, &q, &refw), a.score);
        let s = dp_score(&sc, &read, &q, &refw, w, &mut b).unwrap();
        assert_eq!(s.score, a.score);
        assert_eq!(s.ref_end, a.ref_end);
        // insertion
        let readi = enc(&format!("{}AAA{}", &core[..25], &core[25..]));
        let qi = vec![30u8; readi.len()];
        let w = 6;
        let mut refs = format!("GGGGGG{}", core);
        while refs.len() < readi.len() + 2 * w {
            refs.push('C');
        }
        let refw = enc(&refs);
        let a = dp_align(&sc, &readi, &qi, &refw, w, &mut b).unwrap();
        assert_eq!(a.score, -14);
        assert_eq!(rescore(&sc, &a, &readi, &qi, &refw), a.score);
        assert!(a.cigar.iter().any(|&(l, o)| o == b'I' && l == 3));
    }

    #[test]
    fn local_mode() {
        let sc = Scoring::new(true);
        let core = "ACGTACGTTGCAACGTAGCTAGCTAGGATCCGATCGATTACGG";
        let read = enc(&format!("TTTTTTTTTT{}", core));
        let q = vec![40u8; read.len()];
        let w = 4;
        let mut refs = format!("CCCCCCCCCCCCCC{}", core);
        while refs.len() < read.len() + 2 * w {
            refs.push('G');
        }
        let refw = enc(&refs);
        let mut b = DpBuf::default();
        let a = dp_align(&sc, &read, &q, &refw, w, &mut b).unwrap();
        assert_eq!(a.score, 2 * core.len() as i32);
        assert_eq!(a.cigar[0], (10, b'S'));
        assert_eq!(rescore(&sc, &a, &read, &q, &refw), a.score);
    }
}
