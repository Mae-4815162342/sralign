//! Minimal streaming FASTA reader (plain or gzip-compressed).

use crate::alphabet::encode_base;
use anyhow::{Context, Result};
use flate2::read::MultiGzDecoder;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

/// Open a file, transparently decompressing gzip (detected from magic bytes).
pub fn open_maybe_gz(path: &Path) -> Result<Box<dyn BufRead + Send>> {
    let mut f = File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    drop(f);
    let f = File::open(path)?;
    if n == 2 && magic == [0x1f, 0x8b] {
        Ok(Box::new(BufReader::with_capacity(
            1 << 20,
            MultiGzDecoder::new(BufReader::with_capacity(1 << 20, f)),
        )))
    } else {
        Ok(Box::new(BufReader::with_capacity(1 << 20, f)))
    }
}

/// Call `f(name, encoded_sequence)` for each record of a FASTA file.
pub fn for_each_record<F>(path: &Path, mut f: F) -> Result<()>
where
    F: FnMut(String, Vec<u8>) -> Result<()>,
{
    let mut rdr = open_maybe_gz(path)?;
    let mut line = Vec::with_capacity(1 << 16);
    let mut name: Option<String> = None;
    let mut seq: Vec<u8> = Vec::new();
    loop {
        line.clear();
        let n = rdr.read_until(b'\n', &mut line)?;
        if n == 0 {
            break;
        }
        while matches!(line.last(), Some(b'\n') | Some(b'\r')) {
            line.pop();
        }
        if line.first() == Some(&b'>') {
            if let Some(nm) = name.take() {
                f(nm, std::mem::take(&mut seq))?;
            }
            let header = String::from_utf8_lossy(&line[1..]).to_string();
            let nm = header.split_whitespace().next().unwrap_or("").to_string();
            anyhow::ensure!(!nm.is_empty(), "FASTA record with empty name");
            name = Some(nm);
        } else if name.is_some() {
            seq.extend(line.iter().filter(|b| !b.is_ascii_whitespace()).map(|&b| encode_base(b)));
        }
    }
    if let Some(nm) = name.take() {
        f(nm, seq)?;
    }
    Ok(())
}
