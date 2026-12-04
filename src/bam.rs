//! SAM/BAM output. BAM is written as BGZF blocks compressed in parallel (rayon).

use anyhow::Result;
use flate2::write::DeflateEncoder;
use flate2::Compression;
use rayon::prelude::*;
use std::io::Write;

#[derive(Clone, Debug)]
pub enum TagVal {
    Int(i64),
    Str(String),
}

#[derive(Clone, Debug)]
pub struct SamRec {
    pub name: Vec<u8>,
    pub flag: u16,
    pub ref_id: i32,
    /// 0-based, -1 if none
    pub pos: i64,
    pub mapq: u8,
    pub cigar: Vec<(u32, u8)>,
    pub mate_ref_id: i32,
    pub mate_pos: i64,
    pub tlen: i64,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
    pub tags: Vec<([u8; 2], TagVal)>,
}

pub struct Header {
    pub refs: Vec<(String, u64)>,
    pub read_groups: Vec<(String, String)>, // (id, sample)
    pub command_line: String,
}

impl Header {
    pub fn text(&self) -> String {
        let mut s = String::from("@HD\tVN:1.6\tSO:unsorted\tGO:query\n");
        for (n, l) in &self.refs {
            s += &format!("@SQ\tSN:{n}\tLN:{l}\n");
        }
        for (id, sm) in &self.read_groups {
            s += &format!("@RG\tID:{id}\tSM:{sm}\tPL:ILLUMINA\n");
        }
        s += &format!(
            "@PG\tID:sralign\tPN:sralign\tVN:{}\tCL:{}\n",
            env!("CARGO_PKG_VERSION"),
            self.command_line.replace(['\t', '\n'], " ")
        );
        s
    }
}

fn cigar_op_code(op: u8) -> u32 {
    match op {
        b'M' => 0,
        b'I' => 1,
        b'D' => 2,
        b'N' => 3,
        b'S' => 4,
        b'H' => 5,
        b'P' => 6,
        b'=' => 7,
        _ => 8,
    }
}

/// UCSC binning scheme (SAM spec 5.3), `end` exclusive.
pub fn reg2bin(beg: i64, end: i64) -> u16 {
    let end = end - 1;
    if beg >> 14 == end >> 14 {
        return (((1 << 15) - 1) / 7 + (beg >> 14)) as u16;
    }
    if beg >> 17 == end >> 17 {
        return (((1 << 12) - 1) / 7 + (beg >> 17)) as u16;
    }
    if beg >> 20 == end >> 20 {
        return (((1 << 9) - 1) / 7 + (beg >> 20)) as u16;
    }
    if beg >> 23 == end >> 23 {
        return (((1 << 6) - 1) / 7 + (beg >> 23)) as u16;
    }
    if beg >> 26 == end >> 26 {
        return (((1 << 3) - 1) / 7 + (beg >> 26)) as u16;
    }
    0
}

fn ref_span(cigar: &[(u32, u8)]) -> i64 {
    cigar.iter().filter(|(_, o)| matches!(o, b'M' | b'D' | b'N' | b'=' | b'X')).map(|(l, _)| *l as i64).sum()
}

fn nt16(b: u8) -> u8 {
    match b {
        b'=' => 0,
        b'A' | b'a' => 1,
        b'C' | b'c' => 2,
        b'M' => 3,
        b'G' | b'g' => 4,
        b'R' => 5,
        b'S' => 6,
        b'V' => 7,
        b'T' | b't' => 8,
        b'W' => 9,
        b'Y' => 10,
        b'H' => 11,
        b'K' => 12,
        b'D' => 13,
        b'B' => 14,
        _ => 15,
    }
}

pub fn encode_bam(r: &SamRec, out: &mut Vec<u8>) {
    let start = out.len();
    out.extend_from_slice(&[0u8; 4]); // block_size placeholder
    let span = ref_span(&r.cigar).max(1);
    let bin = if r.pos >= 0 && !r.cigar.is_empty() { reg2bin(r.pos, r.pos + span) } else { reg2bin(r.pos.max(-1), r.pos.max(-1) + 1) };
    out.extend_from_slice(&r.ref_id.to_le_bytes());
    out.extend_from_slice(&(r.pos as i32).to_le_bytes());
    out.push((r.name.len() + 1).min(255) as u8);
    out.push(r.mapq);
    out.extend_from_slice(&bin.to_le_bytes());
    out.extend_from_slice(&(r.cigar.len() as u16).to_le_bytes());
    out.extend_from_slice(&r.flag.to_le_bytes());
    out.extend_from_slice(&(r.seq.len() as u32).to_le_bytes());
    out.extend_from_slice(&r.mate_ref_id.to_le_bytes());
    out.extend_from_slice(&(r.mate_pos as i32).to_le_bytes());
    out.extend_from_slice(&(r.tlen as i32).to_le_bytes());
    out.extend_from_slice(&r.name[..r.name.len().min(254)]);
    out.push(0);
    for &(l, op) in &r.cigar {
        out.extend_from_slice(&((l << 4) | cigar_op_code(op)).to_le_bytes());
    }
    for ch in r.seq.chunks(2) {
        let hi = nt16(ch[0]);
        let lo = if ch.len() > 1 { nt16(ch[1]) } else { 0 };
        out.push((hi << 4) | lo);
    }
    if r.qual.is_empty() {
        out.extend(std::iter::repeat(0xFFu8).take(r.seq.len()));
    } else {
        out.extend(r.qual.iter().map(|&q| q.saturating_sub(33)));
    }
    for (tag, v) in &r.tags {
        out.extend_from_slice(tag);
        match v {
            TagVal::Int(x) => {
                out.push(b'i');
                out.extend_from_slice(&(*x as i32).to_le_bytes());
            }
            TagVal::Str(s) => {
                out.push(b'Z');
                out.extend_from_slice(s.as_bytes());
                out.push(0);
            }
        }
    }
    let bs = (out.len() - start - 4) as u32;
    out[start..start + 4].copy_from_slice(&bs.to_le_bytes());
}

pub fn encode_sam(r: &SamRec, refs: &[(String, u64)], out: &mut Vec<u8>) {
    let rname = |id: i32| if id < 0 { "*".to_string() } else { refs[id as usize].0.clone() };
    let cigar = if r.cigar.is_empty() {
        "*".to_string()
    } else {
        r.cigar.iter().map(|(l, o)| format!("{l}{}", *o as char)).collect::<String>()
    };
    let rnext = if r.mate_ref_id < 0 {
        "*".to_string()
    } else if r.mate_ref_id == r.ref_id {
        "=".to_string()
    } else {
        rname(r.mate_ref_id)
    };
    let _ = write!(
        out,
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t",
        String::from_utf8_lossy(&r.name),
        r.flag,
        rname(r.ref_id),
        r.pos + 1,
        r.mapq,
        cigar,
        rnext,
        r.mate_pos + 1,
        r.tlen
    );
    out.extend_from_slice(&r.seq);
    out.push(b'\t');
    if r.qual.is_empty() {
        out.push(b'*');
    } else {
        out.extend_from_slice(&r.qual);
    }
    for (tag, v) in &r.tags {
        out.push(b'\t');
        out.extend_from_slice(tag);
        match v {
            TagVal::Int(x) => {
                let _ = write!(out, ":i:{x}");
            }
            TagVal::Str(s) => {
                let _ = write!(out, ":Z:{s}");
            }
        }
    }
    out.push(b'\n');
}

// ------------------------------------------------------------------ BGZF

const BGZF_BLOCK: usize = 0xff00;
pub const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0, 0x1b, 0, 0x03, 0, 0, 0, 0, 0, 0, 0, 0, 0,
];

fn bgzf_block(data: &[u8], level: u32) -> Vec<u8> {
    let mut enc = DeflateEncoder::new(Vec::with_capacity(data.len() / 2 + 64), Compression::new(level));
    enc.write_all(data).unwrap();
    let cdata = enc.finish().unwrap();
    let mut crc = crc32fast::Hasher::new();
    crc.update(data);
    let crc = crc.finalize();
    let bsize = cdata.len() + 25;
    let mut out = Vec::with_capacity(bsize + 1);
    out.extend_from_slice(&[0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, b'B', b'C', 0x02, 0]);
    out.extend_from_slice(&(bsize as u16).to_le_bytes());
    out.extend_from_slice(&cdata);
    out.extend_from_slice(&crc.to_le_bytes());
    out.extend_from_slice(&(data.len() as u32).to_le_bytes());
    out
}

/// Output sink: BAM (BGZF, parallel compression) or SAM text.
pub struct AlignmentWriter {
    inner: Box<dyn Write + Send>,
    bam: bool,
    level: u32,
    pending: Vec<u8>,
    refs: Vec<(String, u64)>,
    pub records: u64,
    pub bytes_out: u64,
}

impl AlignmentWriter {
    pub fn new(inner: Box<dyn Write + Send>, bam: bool, level: u32, header: &Header) -> Result<Self> {
        let mut w = AlignmentWriter { inner, bam, level, pending: Vec::with_capacity(1 << 22), refs: header.refs.clone(), records: 0, bytes_out: 0 };
        let text = header.text();
        if bam {
            let mut h = Vec::new();
            h.extend_from_slice(b"BAM\x01");
            h.extend_from_slice(&(text.len() as u32).to_le_bytes());
            h.extend_from_slice(text.as_bytes());
            h.extend_from_slice(&(header.refs.len() as u32).to_le_bytes());
            for (n, l) in &header.refs {
                h.extend_from_slice(&((n.len() + 1) as u32).to_le_bytes());
                h.extend_from_slice(n.as_bytes());
                h.push(0);
                h.extend_from_slice(&(*l as u32).to_le_bytes());
            }
            w.pending.extend_from_slice(&h);
            w.flush_blocks(true)?;
        } else {
            w.inner.write_all(text.as_bytes())?;
        }
        Ok(w)
    }

    pub fn write_batch(&mut self, recs: &[SamRec]) -> Result<()> {
        if self.bam {
            // encode in parallel, then concatenate in order
            let parts: Vec<Vec<u8>> = recs
                .par_chunks(2048)
                .map(|ch| {
                    let mut v = Vec::with_capacity(ch.len() * 400);
                    for r in ch {
                        encode_bam(r, &mut v);
                    }
                    v
                })
                .collect();
            for p in parts {
                self.pending.extend_from_slice(&p);
            }
            self.flush_blocks(false)?;
        } else {
            let refs = &self.refs;
            let parts: Vec<Vec<u8>> = recs
                .par_chunks(2048)
                .map(|ch| {
                    let mut v = Vec::with_capacity(ch.len() * 400);
                    for r in ch {
                        encode_sam(r, refs, &mut v);
                    }
                    v
                })
                .collect();
            for p in parts {
                self.inner.write_all(&p)?;
                self.bytes_out += p.len() as u64;
            }
        }
        self.records += recs.len() as u64;
        Ok(())
    }

    fn flush_blocks(&mut self, all: bool) -> Result<()> {
        let full = if all { self.pending.len() } else { (self.pending.len() / BGZF_BLOCK) * BGZF_BLOCK };
        if full == 0 {
            return Ok(());
        }
        let level = self.level;
        let blocks: Vec<Vec<u8>> = self.pending[..full].par_chunks(BGZF_BLOCK).map(|c| bgzf_block(c, level)).collect();
        for b in blocks {
            self.inner.write_all(&b)?;
            self.bytes_out += b.len() as u64;
        }
        self.pending.drain(..full);
        Ok(())
    }

    pub fn finish(mut self) -> Result<()> {
        if self.bam {
            self.flush_blocks(true)?;
            self.inner.write_all(&BGZF_EOF)?;
        }
        self.inner.flush()?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn bins() {
        assert_eq!(reg2bin(-1, 0), 4680);
        assert_eq!(reg2bin(0, 100), 4681);
    }
    #[test]
    fn eof_block_is_valid_gzip() {
        let b = bgzf_block(b"", 6);
        assert_eq!(b.len(), BGZF_EOF.len());
    }
}
