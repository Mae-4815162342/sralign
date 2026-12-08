//! Read sources: ENA HTTPS streaming (gzip decoded on the fly, with automatic
//! resume on dropped connections), NCBI sra-tools piping (`fastq-dump --stdout`),
//! local files / stdin. Nothing is ever written to disk.
//!
//! Paired-end runs are read in lockstep: R1 and R2 are decompressed by two
//! independent threads and zipped batch by batch, so mate i of R1 is always aligned
//! together with mate i of R2.

use crate::fastq::{FastqReader, Read as FqRead};
use anyhow::{anyhow, bail, Context, Result};
use crossbeam_channel::{bounded, Receiver};
use flate2::read::MultiGzDecoder;
use std::io::{BufRead, BufReader, Read};
use std::process::{Child, Command, Stdio};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Arc;
use std::time::Duration;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Layout {
    Single,
    Paired,
    Auto,
}

impl Layout {
    pub fn parse(s: &str) -> Result<Layout> {
        Ok(match s.to_ascii_lowercase().as_str() {
            "single" | "se" | "single-end" => Layout::Single,
            "paired" | "pe" | "paired-end" => Layout::Paired,
            "auto" => Layout::Auto,
            _ => bail!("unknown layout '{s}' (single|paired|auto)"),
        })
    }
}

/// Global counter of compressed bytes received from the network (for progress).
pub static NET_BYTES: AtomicU64 = AtomicU64::new(0);

// ------------------------------------------------------------------ HTTP

pub fn agent() -> ureq::Agent {
    let tls = ureq::tls::TlsConfig::builder().root_certs(ureq::tls::RootCerts::PlatformVerifier).build();
    let cfg = ureq::Agent::config_builder()
        .tls_config(tls)
        .timeout_connect(Some(Duration::from_secs(30)))
        .timeout_recv_response(Some(Duration::from_secs(120)))
        .timeout_per_read(Some(Duration::from_secs(300)))
        .user_agent(format!("sralign/{}", env!("CARGO_PKG_VERSION")))
        .build();
    ureq::Agent::new_with_config(cfg)
}

/// HTTP body reader that transparently resumes (Range requests) after network errors.
pub struct ResumableHttp {
    agent: ureq::Agent,
    url: String,
    body: Option<ureq::BodyReader<'static>>,
    pos: u64,
    retries: u32,
    max_retries: u32,
}

impl ResumableHttp {
    pub fn open(url: &str) -> Result<ResumableHttp> {
        let mut r = ResumableHttp { agent: agent(), url: url.to_string(), body: None, pos: 0, retries: 0, max_retries: 20 };
        r.connect().with_context(|| format!("cannot open {url}"))?;
        Ok(r)
    }

    fn connect(&mut self) -> Result<()> {
        let mut req = self.agent.get(&self.url);
        if self.pos > 0 {
            req = req.header("Range", format!("bytes={}-", self.pos));
        }
        let resp = req.call().map_err(|e| anyhow!("{e}"))?;
        let status = resp.status().as_u16();
        let mut body = resp.into_body().into_with_config().limit(u64::MAX).reader();
        if self.pos > 0 && status != 206 {
            // server ignored the Range header: skip what we already consumed
            let mut skip = self.pos;
            let mut sink = [0u8; 65536];
            while skip > 0 {
                let n = body.read(&mut sink[..skip.min(65536) as usize])?;
                if n == 0 {
                    bail!("stream ended while resuming");
                }
                skip -= n as u64;
            }
        }
        self.body = Some(body);
        Ok(())
    }
}

impl Read for ResumableHttp {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        loop {
            if self.body.is_none() {
                if let Err(e) = self.connect() {
                    self.retries += 1;
                    if self.retries > self.max_retries {
                        return Err(std::io::Error::other(e.to_string()));
                    }
                    log::warn!("reconnecting to {} (attempt {}): {e}", self.url, self.retries);
                    std::thread::sleep(Duration::from_secs((2u64 << self.retries.min(5)).min(60)));
                    continue;
                }
            }
            match self.body.as_mut().unwrap().read(buf) {
                Ok(n) => {
                    self.pos += n as u64;
                    NET_BYTES.fetch_add(n as u64, Ordering::Relaxed);
                    if n > 0 {
                        self.retries = 0;
                    }
                    return Ok(n);
                }
                Err(e) => {
                    self.retries += 1;
                    if self.retries > self.max_retries {
                        return Err(e);
                    }
                    log::warn!("network error on {} at byte {} ({e}); resuming", self.url, self.pos);
                    self.body = None;
                    std::thread::sleep(Duration::from_secs(2));
                }
            }
        }
    }
}

/// Wrap a raw byte stream, decompressing gzip if the magic bytes say so.
fn maybe_gunzip(raw: Box<dyn Read + Send>) -> Result<Box<dyn BufRead + Send>> {
    let mut br = BufReader::with_capacity(1 << 20, raw);
    let head = br.fill_buf()?;
    if head.len() >= 2 && head[0] == 0x1f && head[1] == 0x8b {
        Ok(Box::new(BufReader::with_capacity(1 << 20, MultiGzDecoder::new(br))))
    } else {
        Ok(Box::new(br))
    }
}

fn normalize_url(s: &str) -> String {
    if s.starts_with("ftp.") || s.starts_with("ftp.sra.ebi.ac.uk") {
        format!("https://{s}")
    } else if let Some(rest) = s.strip_prefix("ftp://") {
        format!("https://{rest}")
    } else {
        s.to_string()
    }
}

/// Open a local path, '-' (stdin) or an http(s)/ftp URL as a FASTQ text stream.
pub fn open_stream(spec: &str) -> Result<Box<dyn BufRead + Send>> {
    let raw: Box<dyn Read + Send> = if spec == "-" {
        Box::new(std::io::stdin())
    } else if spec.starts_with("http://") || spec.starts_with("https://") || spec.starts_with("ftp://") || spec.starts_with("ftp.") {
        Box::new(ResumableHttp::open(&normalize_url(spec))?)
    } else {
        Box::new(std::fs::File::open(spec).with_context(|| format!("cannot open {spec}"))?)
    };
    maybe_gunzip(raw)
}

// ------------------------------------------------------------------ accession resolution

#[derive(Clone, Debug)]
pub struct RunInfo {
    pub run: String,
    pub layout: Layout,
    pub urls: Vec<String>,
    pub read_count: Option<u64>,
    pub bytes: Option<u64>,
}

/// Resolve any INSDC accession (run SRR/ERR/DRR, experiment SRX, sample, study SRP/PRJNA...)
/// to its runs and FASTQ URLs through the ENA portal API.
pub fn resolve_ena(accession: &str, base: Option<&str>) -> Result<Vec<RunInfo>> {
    let base = base.unwrap_or("https://www.ebi.ac.uk/ena/portal/api");
    let url = format!(
        "{base}/filereport?accession={accession}&result=read_run&fields=run_accession,library_layout,fastq_ftp,fastq_bytes,read_count&format=tsv"
    );
    let mut resp = agent().get(&url).call().map_err(|e| anyhow!("ENA query failed for {accession}: {e}"))?;
    let text = resp.body_mut().read_to_string().map_err(|e| anyhow!("{e}"))?;
    parse_ena_tsv(&text)
}

pub fn parse_ena_tsv(text: &str) -> Result<Vec<RunInfo>> {
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().ok_or_else(|| anyhow!("empty ENA response"))?.split('\t').collect();
    let col = |n: &str| header.iter().position(|h| *h == n);
    let (ci_run, ci_lay, ci_ftp) = (
        col("run_accession").ok_or_else(|| anyhow!("ENA response without run_accession"))?,
        col("library_layout"),
        col("fastq_ftp").ok_or_else(|| anyhow!("ENA response without fastq_ftp"))?,
    );
    let ci_bytes = col("fastq_bytes");
    let ci_count = col("read_count");
    let mut runs = Vec::new();
    for l in lines {
        if l.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = l.split('\t').collect();
        let get = |i: Option<usize>| i.and_then(|i| f.get(i)).copied().unwrap_or("");
        let run = get(Some(ci_run)).to_string();
        let files: Vec<String> = get(Some(ci_ftp)).split(';').filter(|s| !s.is_empty()).map(normalize_url).collect();
        let r1 = files.iter().find(|u| u.ends_with("_1.fastq.gz"));
        let r2 = files.iter().find(|u| u.ends_with("_2.fastq.gz"));
        let declared = get(ci_lay).to_ascii_uppercase();
        let (layout, urls) = match (r1, r2) {
            (Some(a), Some(b)) => (Layout::Paired, vec![a.clone(), b.clone()]),
            _ => {
                let single = files.iter().find(|u| !u.ends_with("_2.fastq.gz")).cloned();
                match single {
                    Some(u) => (Layout::Single, vec![u]),
                    None => {
                        log::warn!("run {run}: no FASTQ files available at ENA");
                        (if declared == "PAIRED" { Layout::Paired } else { Layout::Single }, vec![])
                    }
                }
            }
        };
        let bytes = get(ci_bytes).split(';').filter_map(|x| x.parse::<u64>().ok()).reduce(|a, b| a + b);
        let read_count = get(ci_count).parse::<u64>().ok();
        runs.push(RunInfo { run, layout, urls, read_count, bytes });
    }
    if runs.is_empty() {
        bail!("no runs found");
    }
    Ok(runs)
}

// ------------------------------------------------------------------ input definition

pub enum InputSpec {
    /// one FASTQ stream (local/URL/stdin)
    Single(String),
    /// two FASTQ streams read in lockstep
    Paired(String, String),
    /// one interleaved stream (mates consecutive), e.g. `fastq-dump --split-spot -Z`
    Interleaved(String),
    /// sra-tools pipe for a run accession
    SraTools { accession: String, tool: String, layout: Layout, extra: Vec<String> },
}

/// A batch of reads ready to align.
#[derive(Default)]
pub struct Batch {
    pub singles: Vec<FqRead>,
    pub pairs: Vec<(FqRead, FqRead)>,
    pub serial: u64,
}

impl Batch {
    pub fn len(&self) -> usize {
        self.singles.len() + self.pairs.len()
    }
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

const CHUNK: usize = 4096;

/// Spawn a thread that parses FASTQ from `rdr` and sends chunks of records.
fn spawn_parser(rdr: Box<dyn BufRead + Send>, name: String) -> Receiver<Result<Vec<FqRead>>> {
    let (tx, rx) = bounded::<Result<Vec<FqRead>>>(8);
    std::thread::Builder::new()
        .name(format!("parse-{name}"))
        .spawn(move || {
            let mut fq = FastqReader::new(rdr);
            loop {
                let mut v = Vec::with_capacity(CHUNK);
                let mut err = None;
                while v.len() < CHUNK {
                    match fq.next_record() {
                        Ok(Some(r)) => v.push(r),
                        Ok(None) => break,
                        Err(e) => {
                            err = Some(e);
                            break;
                        }
                    }
                }
                let eof = v.len() < CHUNK;
                if !v.is_empty() && tx.send(Ok(v)).is_err() {
                    return;
                }
                if let Some(e) = err {
                    let _ = tx.send(Err(e.context(format!("while reading {name}"))));
                    return;
                }
                if eof {
                    return;
                }
            }
        })
        .expect("thread spawn");
    rx
}

/// Pull-based record queue over a parser channel.
struct Queue {
    rx: Receiver<Result<Vec<FqRead>>>,
    buf: std::collections::VecDeque<FqRead>,
    done: bool,
}

impl Queue {
    fn new(rx: Receiver<Result<Vec<FqRead>>>) -> Self {
        Queue { rx, buf: Default::default(), done: false }
    }
    fn next(&mut self) -> Result<Option<FqRead>> {
        while self.buf.is_empty() && !self.done {
            match self.rx.recv() {
                Ok(Ok(v)) => self.buf.extend(v),
                Ok(Err(e)) => return Err(e),
                Err(_) => self.done = true,
            }
        }
        Ok(self.buf.pop_front())
    }
    fn peek(&mut self) -> Result<Option<&FqRead>> {
        if self.buf.is_empty() {
            if let Some(r) = self.next()? {
                self.buf.push_front(r);
            }
        }
        Ok(self.buf.front())
    }
}

enum Mode {
    Single(Queue),
    Paired(Queue, Queue),
    Interleaved(Queue),
}

/// Batch producer over any input. Owns the child process for sra-tools pipes.
pub struct BatchReader {
    mode: Mode,
    batch_size: usize,
    serial: u64,
    child: Option<Child>,
    pub layout: Layout,
    pub label: String,
}

fn spawn_sra_tool(accession: &str, tool: &str, extra: &[String]) -> Result<(Child, Box<dyn BufRead + Send>)> {
    let mut cmd = Command::new(tool);
    if tool.ends_with("fasterq-dump") {
        cmd.args(["--split-spot", "--stdout", "--skip-technical"]);
    } else {
        cmd.args(["--split-spot", "--stdout", "--skip-technical", "--readids"]);
    }
    cmd.args(extra).arg(accession).stdout(Stdio::piped()).stderr(Stdio::inherit());
    let mut child = cmd.spawn().with_context(|| format!("cannot run '{tool}' (is sra-tools installed and in PATH?)"))?;
    let out = child.stdout.take().unwrap();
    Ok((child, Box::new(BufReader::with_capacity(1 << 20, out))))
}

/// Strip a trailing ".1"/".2" mate suffix added by fastq-dump --readids.
/// Only applied to SRA-style names `ACC.spot.mate` (two dots) to avoid confusing
/// `SRR1.1` (spot 1) with a mate suffix.
fn spot_name(n: &[u8]) -> &[u8] {
    if n.iter().filter(|&&c| c == b'.').count() >= 2
        && n.len() > 2 && n[n.len() - 2] == b'.' && (n[n.len() - 1] == b'1' || n[n.len() - 1] == b'2') {
        &n[..n.len() - 2]
    } else {
        n
    }
}

impl BatchReader {
    pub fn open(spec: &InputSpec, batch_size: usize) -> Result<BatchReader> {
        let (mode, layout, child, label) = match spec {
            InputSpec::Single(s) => (Mode::Single(Queue::new(spawn_parser(open_stream(s)?, s.clone()))), Layout::Single, None, s.clone()),
            InputSpec::Paired(a, b) => (
                Mode::Paired(Queue::new(spawn_parser(open_stream(a)?, a.clone())), Queue::new(spawn_parser(open_stream(b)?, b.clone()))),
                Layout::Paired,
                None,
                format!("{a} + {b}"),
            ),
            InputSpec::Interleaved(s) => (Mode::Interleaved(Queue::new(spawn_parser(open_stream(s)?, s.clone()))), Layout::Paired, None, s.clone()),
            InputSpec::SraTools { accession, tool, layout, extra } => {
                let (child, out) = spawn_sra_tool(accession, tool, extra)?;
                let mut q = Queue::new(spawn_parser(out, accession.clone()));
                let lay = match layout {
                    Layout::Auto => {
                        // paired runs dumped with --split-spot have consecutive mates of the same spot
                        let first = q.next()?;
                        let lay = match first {
                            None => Layout::Single,
                            Some(f) => {
                                let paired = match q.peek()? {
                                    Some(s) => spot_name(&s.name) == spot_name(&f.name),
                                    None => false,
                                };
                                q.buf.push_front(f);
                                if paired {
                                    Layout::Paired
                                } else {
                                    Layout::Single
                                }
                            }
                        };
                        log::info!("{accession}: detected {:?}-end layout", lay);
                        lay
                    }
                    l => *l,
                };
                let mode = if lay == Layout::Paired { Mode::Interleaved(q) } else { Mode::Single(q) };
                (mode, lay, Some(child), accession.clone())
            }
        };
        Ok(BatchReader { mode, batch_size, serial: 0, child, layout, label })
    }

    pub fn next_batch(&mut self) -> Result<Option<Batch>> {
        let mut b = Batch { serial: self.serial, ..Default::default() };
        let n = self.batch_size;
        match &mut self.mode {
            Mode::Single(q) => {
                while b.singles.len() < n {
                    match q.next()? {
                        Some(r) => b.singles.push(r),
                        None => break,
                    }
                }
            }
            Mode::Paired(q1, q2) => {
                while b.pairs.len() < n {
                    match (q1.next()?, q2.next()?) {
                        (Some(mut a), Some(mut c)) => {
                            if spot_name(&a.name) != spot_name(&c.name) {
                                bail!(
                                    "R1/R2 out of sync: '{}' vs '{}' (files must list mates in the same order)",
                                    String::from_utf8_lossy(&a.name),
                                    String::from_utf8_lossy(&c.name)
                                );
                            }
                            let sn = spot_name(&a.name).to_vec();
                            a.name = sn.clone();
                            c.name = sn;
                            b.pairs.push((a, c));
                        }
                        (None, None) => break,
                        _ => bail!("R1 and R2 have a different number of reads"),
                    }
                }
            }
            Mode::Interleaved(q) => {
                while b.pairs.len() + b.singles.len() < n {
                    let Some(mut a) = q.next()? else { break };
                    let same = matches!(q.peek()?, Some(c) if spot_name(&c.name) == spot_name(&a.name));
                    let sn = spot_name(&a.name).to_vec();
                    a.name = sn.clone();
                    if same {
                        let mut c = q.next()?.unwrap();
                        c.name = sn;
                        b.pairs.push((a, c));
                    } else {
                        b.singles.push(a);
                    }
                }
            }
        }
        if b.is_empty() {
            if let Some(mut ch) = self.child.take() {
                let st = ch.wait()?;
                if !st.success() {
                    bail!(
                        "sra-tools failed on {} ({st}). If it printed 'Failed to call external services', \
                         sra-tools cannot reach NCBI: update sra-tools (>= 3.0), check network/proxy access \
                         to *.ncbi.nlm.nih.gov (vdb-config --interactive), or use --source ena",
                        self.label
                    );
                }
            }
            return Ok(None);
        }
        self.serial += 1;
        Ok(Some(b))
    }
}

impl Drop for BatchReader {
    fn drop(&mut self) {
        if let Some(mut ch) = self.child.take() {
            let _ = ch.kill();
            let _ = ch.wait();
        }
    }
}

pub fn shared_counter() -> Arc<AtomicU64> {
    Arc::new(AtomicU64::new(0))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn ena_tsv() {
        let t = "run_accession\tlibrary_layout\tfastq_ftp\tfastq_bytes\tread_count\n\
SRR1\tPAIRED\tftp.sra.ebi.ac.uk/vol1/fastq/SRR1/SRR1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/fastq/SRR1/SRR1_1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/fastq/SRR1/SRR1_2.fastq.gz\t1;2;3\t10\n\
SRR2\tSINGLE\tftp.sra.ebi.ac.uk/vol1/fastq/SRR2/SRR2.fastq.gz\t5\t7\n";
        let r = parse_ena_tsv(t).unwrap();
        assert_eq!(r[0].layout, Layout::Paired);
        assert_eq!(r[0].urls[0], "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR1/SRR1_1.fastq.gz");
        assert_eq!(r[1].layout, Layout::Single);
        assert_eq!(r[1].read_count, Some(7));
        assert_eq!(r[0].bytes, Some(6));
    }
    #[test]
    fn spot() {
        assert_eq!(spot_name(b"SRR1.5.1"), b"SRR1.5");
        assert_eq!(spot_name(b"SRR1.5"), b"SRR1.5");
        assert_eq!(spot_name(b"SRR1.1"), b"SRR1.1");
    }
}
