//! FASTQ record parsing from any `BufRead` (file, gzip stream, HTTP stream, pipe).

use anyhow::{bail, Result};
use std::io::BufRead;

#[derive(Clone, Debug, Default)]
pub struct Read {
    /// read name (up to first whitespace, without '@' and without /1 /2 suffix)
    pub name: Vec<u8>,
    /// ASCII sequence
    pub seq: Vec<u8>,
    /// ASCII phred+33 qualities (same length as seq)
    pub qual: Vec<u8>,
}

pub struct FastqReader<R: BufRead> {
    inner: R,
    line: Vec<u8>,
    peeked: Option<Read>,
    pub records: u64,
}

fn trim(v: &mut Vec<u8>) {
    while matches!(v.last(), Some(b'\n') | Some(b'\r')) {
        v.pop();
    }
}

/// Normalise a read name: drop leading '@', anything after whitespace and /1 /2 suffixes.
pub fn normalize_name(raw: &[u8]) -> Vec<u8> {
    let raw = raw.strip_prefix(b"@").unwrap_or(raw);
    let end = raw.iter().position(|b| b.is_ascii_whitespace()).unwrap_or(raw.len());
    let mut n = raw[..end].to_vec();
    if n.len() > 2 && n[n.len() - 2] == b'/' && (n[n.len() - 1] == b'1' || n[n.len() - 1] == b'2') {
        n.truncate(n.len() - 2);
    }
    n
}

impl<R: BufRead> FastqReader<R> {
    pub fn new(inner: R) -> Self {
        FastqReader { inner, line: Vec::with_capacity(512), peeked: None, records: 0 }
    }

    fn read_line(&mut self) -> Result<bool> {
        self.line.clear();
        let n = self.inner.read_until(b'\n', &mut self.line)?;
        trim(&mut self.line);
        Ok(n > 0)
    }

    pub fn push_back(&mut self, r: Read) {
        self.peeked = Some(r);
    }

    /// Read the next record, or None at EOF.
    pub fn next_record(&mut self) -> Result<Option<Read>> {
        if let Some(r) = self.peeked.take() {
            return Ok(Some(r));
        }
        // skip blank lines
        loop {
            if !self.read_line()? {
                return Ok(None);
            }
            if !self.line.is_empty() {
                break;
            }
        }
        if self.line[0] != b'@' {
            bail!("malformed FASTQ: expected '@' at record {}, got {:?}", self.records + 1, String::from_utf8_lossy(&self.line));
        }
        let name = normalize_name(&self.line);
        if !self.read_line()? {
            bail!("truncated FASTQ record");
        }
        let seq = self.line.clone();
        if !self.read_line()? || self.line.first() != Some(&b'+') {
            bail!("malformed FASTQ: missing '+' line");
        }
        if !self.read_line()? {
            bail!("truncated FASTQ record (quality)");
        }
        let mut qual = self.line.clone();
        if qual.len() != seq.len() {
            // some SRA dumps omit qualities; tolerate by padding with 'I'
            if qual.is_empty() {
                qual = vec![b'I'; seq.len()];
            } else {
                bail!("FASTQ sequence/quality length mismatch for {}", String::from_utf8_lossy(&name));
            }
        }
        self.records += 1;
        Ok(Some(Read { name, seq, qual }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn parse() {
        let data = b"@r1/1 extra\nACGT\n+\nIIII\n\n@r2 x\nAC\n+r2\n#I\n";
        let mut r = FastqReader::new(&data[..]);
        let a = r.next_record().unwrap().unwrap();
        assert_eq!(a.name, b"r1");
        assert_eq!(a.seq, b"ACGT");
        let b = r.next_record().unwrap().unwrap();
        assert_eq!(b.name, b"r2");
        assert_eq!(b.qual, b"#I");
        assert!(r.next_record().unwrap().is_none());
    }
}
