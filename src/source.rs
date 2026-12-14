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

/// Bytes already delivered that are requested again at each resume and compared with
/// what the server sends back (detects servers that resume at the wrong offset).
const OVERLAP: usize = 256 * 1024;

/// Why (re)opening the stream failed.
enum OpenError {
    /// network problem: worth retrying
    Retry(anyhow::Error),
    /// the server did not honour the requested range: a full re-download can recover
    BadRange(anyhow::Error),
    /// the file changed or the server returns inconsistent data: retrying cannot help
    Fatal(anyhow::Error),
}

impl From<ureq::Error> for OpenError {
    fn from(e: ureq::Error) -> Self {
        OpenError::Retry(anyhow!("{e}"))
    }
}

impl From<std::io::Error> for OpenError {
    fn from(e: std::io::Error) -> Self {
        OpenError::Retry(anyhow!("{e}"))
    }
}

/// HTTP body reader that resumes after network errors without ever corrupting data.
///
/// At each resume it:
/// * asks again for the last 256 KiB already delivered (`Range: bytes=pos-256K-`) and
///   checks that the server returns exactly the same bytes; on mismatch (server resuming
///   at the wrong offset) it re-downloads the file from the start, skipping what was
///   already delivered, and verifies the overlap again;
/// * checks the `Content-Range` announced by the server, the total size and the ETag,
///   with `If-Range` so that a file changed on the server is never spliced;
/// * asks for the raw bytes (`Accept-Encoding: identity`, no transparent decompression).
///
/// At the end of the stream it checks the total size and, when known (ENA provides it),
/// the MD5 of the whole file. Any inconsistency is a hard error, never silent corruption.
pub struct ResumableHttp {
    agent: ureq::Agent,
    url: String,
    body: Option<ureq::BodyReader<'static>>,
    pos: u64,
    total: Option<u64>,
    etag: Option<String>,
    tail: Vec<u8>,
    md5: Option<(md5::Md5, String)>,
    retries: u32,
    max_retries: u32,
    resumes: u32,
    done: bool,
}

fn header(resp: &ureq::http::Response<ureq::Body>, name: &str) -> Option<String> {
    resp.headers().get(name).and_then(|v| v.to_str().ok()).map(|s| s.trim().to_string())
}

/// Parse `Content-Range: bytes START-END/TOTAL`.
fn parse_content_range(v: &str) -> Option<(u64, u64, Option<u64>)> {
    let v = v.trim().strip_prefix("bytes")?.trim();
    let (range, total) = v.split_once('/')?;
    let (s, e) = range.split_once('-')?;
    let total = if total.trim() == "*" { None } else { Some(total.trim().parse().ok()?) };
    Some((s.trim().parse().ok()?, e.trim().parse().ok()?, total))
}

fn read_full(body: &mut ureq::BodyReader<'static>, n: usize) -> std::io::Result<Vec<u8>> {
    let mut v = vec![0u8; n];
    body.read_exact(&mut v)?;
    NET_BYTES.fetch_add(n as u64, Ordering::Relaxed);
    Ok(v)
}

fn skip_bytes(body: &mut ureq::BodyReader<'static>, mut n: u64) -> std::io::Result<()> {
    let mut sink = vec![0u8; 1 << 16];
    while n > 0 {
        let k = body.read(&mut sink[..n.min(1 << 16) as usize])?;
        if k == 0 {
            return Err(std::io::Error::new(std::io::ErrorKind::UnexpectedEof, "stream ended while skipping"));
        }
        NET_BYTES.fetch_add(k as u64, Ordering::Relaxed);
        n -= k as u64;
    }
    Ok(())
}

impl ResumableHttp {
    /// Open `url`; `md5` is the expected MD5 (hex) of the whole file, if known.
    pub fn open(url: &str, md5: Option<String>) -> Result<ResumableHttp> {
        use md5::Digest;
        let mut r = ResumableHttp {
            agent: agent(),
            url: url.to_string(),
            body: None,
            pos: 0,
            total: None,
            etag: None,
            tail: Vec::with_capacity(2 * OVERLAP),
            md5: md5.filter(|m| !m.is_empty()).map(|m| (md5::Md5::new(), m.to_ascii_lowercase())),
            retries: 0,
            max_retries: 20,
            resumes: 0,
            done: false,
        };
        match r.request(0, false) {
            Ok(body) => r.body = Some(body),
            Err(OpenError::Retry(e)) | Err(OpenError::BadRange(e)) | Err(OpenError::Fatal(e)) => {
                return Err(e.context(format!("cannot open {url}")))
            }
        }
        Ok(r)
    }

    /// Issue a GET whose body is positioned at byte `start` of the file, either with a
    /// Range request (`ranged`) or by skipping from the beginning of a full response.
    fn request(&mut self, start: u64, ranged: bool) -> Result<ureq::BodyReader<'static>, OpenError> {
        let mut req = self.agent.get(&self.url).header("Accept-Encoding", "identity");
        if ranged && start > 0 {
            req = req.header("Range", format!("bytes={start}-"));
            if let Some(et) = &self.etag {
                // if the file changed, the server answers 200 with the new file instead
                req = req.header("If-Range", et.as_str());
            }
        }
        let resp = req.call()?;
        let status = resp.status().as_u16();
        let etag = header(&resp, "etag");
        let clen: Option<u64> = header(&resp, "content-length").and_then(|v| v.parse().ok());
        let crange = header(&resp, "content-range");
        if let Some(enc) = header(&resp, "content-encoding") {
            if !enc.eq_ignore_ascii_case("identity") {
                return Err(OpenError::Fatal(anyhow!("server applied Content-Encoding '{enc}' despite Accept-Encoding: identity")));
            }
        }
        if let (Some(known), Some(new)) = (&self.etag, &etag) {
            if known != new {
                return Err(OpenError::Fatal(anyhow!("file changed on the server during the download (ETag {known} -> {new})")));
            }
        }
        let file_size = match status {
            206 => {
                let (s, _e, t) = crange
                    .as_deref()
                    .and_then(parse_content_range)
                    .ok_or_else(|| OpenError::Retry(anyhow!("206 response without a valid Content-Range")))?;
                if s != start {
                    // the server does not honour the requested offset: do not trust its ranges
                    return Err(OpenError::BadRange(anyhow!("server resumed at byte {s} instead of {start}")));
                }
                t
            }
            200 => clen,
            _ => return Err(OpenError::Retry(anyhow!("unexpected HTTP status {status}"))),
        };
        match (self.total, file_size) {
            (Some(a), Some(b)) if a != b => {
                return Err(OpenError::Fatal(anyhow!("file size changed on the server during the download ({a} -> {b} bytes)")))
            }
            (None, Some(b)) => self.total = Some(b),
            _ => {}
        }
        if self.etag.is_none() {
            self.etag = etag;
        }
        let mut body = resp.into_body().into_with_config().limit(u64::MAX).reader();
        if status == 200 && start > 0 {
            skip_bytes(&mut body, start)?;
        }
        Ok(body)
    }

    /// Reconnect at `self.pos`, verifying that the server returns the same bytes.
    fn resume(&mut self) -> Result<(), OpenError> {
        let ov = self.tail.len().min(OVERLAP).min(self.pos as usize);
        let start = self.pos - ov as u64;
        let expected = self.tail[self.tail.len() - ov..].to_vec();
        // 1. ranged request starting `ov` bytes before the resume point
        let ranged = match self.request(start, true) {
            Ok(mut b) => {
                let got = read_full(&mut b, ov)?;
                if got == expected {
                    log::info!("[stream] {}: resumed at byte {} (the {} bytes of overlap match)", self.url, self.pos, ov);
                    Some(b)
                } else {
                    log::warn!(
                        "[stream] {}: data returned after resuming at byte {} does not match the {} bytes already \
                         received; re-downloading from the start",
                        self.url,
                        self.pos,
                        ov
                    );
                    None
                }
            }
            Err(OpenError::BadRange(e)) => {
                log::warn!("[stream] {}: {e:#}; re-downloading from the start", self.url);
                None
            }
            Err(e) => return Err(e),
        };
        // 2. fall back to a full download, skipping what was already delivered
        let body = match ranged {
            Some(b) => b,
            None => {
                let mut b = match self.request(start, false) {
                    Ok(b) => b,
                    Err(OpenError::BadRange(e)) => return Err(OpenError::Fatal(e)),
                    Err(e) => return Err(e),
                };
                let again = read_full(&mut b, ov)?;
                if again != expected {
                    return Err(OpenError::Fatal(anyhow!(
                        "the server returns different data for bytes {start}-{} than before: refusing to continue",
                        self.pos
                    )));
                }
                log::info!("[stream] {}: full re-download matches the data already received; continuing at byte {}", self.url, self.pos);
                b
            }
        };
        self.resumes += 1;
        self.body = Some(body);
        Ok(())
    }

    fn deliver(&mut self, data: &[u8]) {
        use md5::Digest;
        self.pos += data.len() as u64;
        NET_BYTES.fetch_add(data.len() as u64, Ordering::Relaxed);
        if let Some((ctx, _)) = self.md5.as_mut() {
            ctx.update(data);
        }
        self.tail.extend_from_slice(data);
        if self.tail.len() > 2 * OVERLAP {
            let cut = self.tail.len() - OVERLAP;
            self.tail.drain(..cut);
        }
    }

    fn finish(&mut self) -> std::io::Result<()> {
        use md5::Digest;
        self.done = true;
        if let Some((ctx, want)) = self.md5.take() {
            let got: String = ctx.finalize().iter().map(|b| format!("{b:02x}")).collect();
            if got != want {
                return Err(std::io::Error::other(format!(
                    "MD5 mismatch for {}: expected {want}, got {got} (corrupted download)",
                    self.url
                )));
            }
            log::info!("[stream] {}: {} bytes, MD5 verified{}", self.url, self.pos, if self.resumes > 0 { format!(" after {} resume(s)", self.resumes) } else { String::new() });
        }
        Ok(())
    }
}

impl Read for ResumableHttp {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        if self.done || buf.is_empty() {
            return Ok(0);
        }
        loop {
            if self.body.is_none() {
                match self.resume() {
                    Ok(()) => {}
                    Err(OpenError::Fatal(e)) | Err(OpenError::BadRange(e)) => {
                        return Err(std::io::Error::other(format!("{}: {e:#}", self.url)))
                    }
                    Err(OpenError::Retry(e)) => {
                        self.retries += 1;
                        if self.retries > self.max_retries {
                            return Err(std::io::Error::other(format!("{}: giving up after {} attempts: {e:#}", self.url, self.max_retries)));
                        }
                        log::warn!("[stream] reconnecting to {} at byte {} (attempt {}): {e:#}", self.url, self.pos, self.retries);
                        std::thread::sleep(Duration::from_secs((1u64 << self.retries.min(5)).min(30)));
                        continue;
                    }
                }
            }
            match self.body.as_mut().unwrap().read(buf) {
                Ok(0) => {
                    if let Some(t) = self.total {
                        if self.pos < t {
                            log::warn!("[stream] {}: connection closed at byte {} of {}; resuming", self.url, self.pos, t);
                            self.body = None;
                            self.retries += 1;
                            if self.retries > self.max_retries {
                                return Err(std::io::Error::other(format!("{}: truncated at byte {} of {}", self.url, self.pos, t)));
                            }
                            continue;
                        }
                    }
                    self.finish()?;
                    return Ok(0);
                }
                Ok(n) => {
                    if let Some(t) = self.total {
                        if self.pos + n as u64 > t {
                            return Err(std::io::Error::other(format!("{}: server sent more than the {} bytes announced", self.url, t)));
                        }
                    }
                    self.deliver(&buf[..n]);
                    self.retries = 0;
                    return Ok(n);
                }
                Err(e) => {
                    log::warn!("[stream] {}: network error at byte {} ({e}); resuming", self.url, self.pos);
                    self.body = None;
                    self.retries += 1;
                    if self.retries > self.max_retries {
                        return Err(e);
                    }
                    std::thread::sleep(Duration::from_secs(1));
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
/// `md5` (hex) is checked at the end of a remote download when given.
pub fn open_stream(spec: &str, md5: Option<String>) -> Result<Box<dyn BufRead + Send>> {
    let raw: Box<dyn Read + Send> = if spec == "-" {
        Box::new(std::io::stdin())
    } else if spec.starts_with("http://") || spec.starts_with("https://") || spec.starts_with("ftp://") || spec.starts_with("ftp.") {
        Box::new(ResumableHttp::open(&normalize_url(spec), md5)?)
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
    /// expected MD5 of each file of `urls` (from ENA), empty string when unknown
    pub md5: Vec<String>,
    pub read_count: Option<u64>,
    pub bytes: Option<u64>,
}

/// Resolve any INSDC accession (run SRR/ERR/DRR, experiment SRX, sample, study SRP/PRJNA...)
/// to its runs and FASTQ URLs through the ENA portal API.
pub fn resolve_ena(accession: &str, base: Option<&str>) -> Result<Vec<RunInfo>> {
    let base = base.unwrap_or("https://www.ebi.ac.uk/ena/portal/api");
    let url = format!(
        "{base}/filereport?accession={accession}&result=read_run&fields=run_accession,library_layout,fastq_ftp,fastq_bytes,fastq_md5,read_count&format=tsv"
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
    let ci_md5 = col("fastq_md5");
    let mut runs = Vec::new();
    for l in lines {
        if l.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = l.split('\t').collect();
        let get = |i: Option<usize>| i.and_then(|i| f.get(i)).copied().unwrap_or("");
        let run = get(Some(ci_run)).to_string();
        let files: Vec<String> = get(Some(ci_ftp)).split(';').filter(|s| !s.is_empty()).map(normalize_url).collect();
        let md5s: Vec<&str> = get(ci_md5).split(';').collect();
        let md5_of = |u: &String| -> String {
            files.iter().position(|f| f == u).and_then(|i| md5s.get(i)).map(|m| m.trim().to_string()).unwrap_or_default()
        };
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
        let md5 = urls.iter().map(md5_of).collect();
        runs.push(RunInfo { run, layout, urls, md5, read_count, bytes });
    }
    if runs.is_empty() {
        bail!("no runs found");
    }
    Ok(runs)
}

// ------------------------------------------------------------------ input definition

pub enum InputSpec {
    /// one FASTQ stream (local/URL/stdin), with the expected MD5 of a remote file if known
    Single(String, Option<String>),
    /// two FASTQ streams read in lockstep (with their expected MD5s)
    Paired(String, String, Option<String>, Option<String>),
    /// one interleaved stream (mates consecutive), e.g. `fastq-dump --split-spot -Z`
    Interleaved(String, Option<String>),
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
            InputSpec::Single(s, m) => (
                Mode::Single(Queue::new(spawn_parser(open_stream(s, m.clone())?, s.clone()))),
                Layout::Single,
                None,
                s.clone(),
            ),
            InputSpec::Paired(a, b, ma, mb) => (
                Mode::Paired(
                    Queue::new(spawn_parser(open_stream(a, ma.clone())?, a.clone())),
                    Queue::new(spawn_parser(open_stream(b, mb.clone())?, b.clone())),
                ),
                Layout::Paired,
                None,
                format!("{a} + {b}"),
            ),
            InputSpec::Interleaved(s, m) => (
                Mode::Interleaved(Queue::new(spawn_parser(open_stream(s, m.clone())?, s.clone()))),
                Layout::Paired,
                None,
                s.clone(),
            ),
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
        let t = "run_accession\tlibrary_layout\tfastq_ftp\tfastq_bytes\tfastq_md5\tread_count\n\
SRR1\tPAIRED\tftp.sra.ebi.ac.uk/vol1/fastq/SRR1/SRR1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/fastq/SRR1/SRR1_1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/fastq/SRR1/SRR1_2.fastq.gz\t1;2;3\taaa;bbb;ccc\t10\n\
SRR2\tSINGLE\tftp.sra.ebi.ac.uk/vol1/fastq/SRR2/SRR2.fastq.gz\t5\tddd\t7\n";
        let r = parse_ena_tsv(t).unwrap();
        assert_eq!(r[0].layout, Layout::Paired);
        assert_eq!(r[0].urls[0], "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR1/SRR1_1.fastq.gz");
        assert_eq!(r[1].layout, Layout::Single);
        assert_eq!(r[1].read_count, Some(7));
        assert_eq!(r[0].bytes, Some(6));
        // MD5s follow the selected files (the orphan-reads file is skipped)
        assert_eq!(r[0].md5, vec!["bbb".to_string(), "ccc".to_string()]);
        assert_eq!(r[1].md5, vec!["ddd".to_string()]);
    }
    #[test]
    fn content_range() {
        assert_eq!(parse_content_range("bytes 100-199/1000"), Some((100, 199, Some(1000))));
        assert_eq!(parse_content_range("bytes 0-9/*"), Some((0, 9, None)));
        assert_eq!(parse_content_range("items 0-9/10"), None);
    }
    #[test]
    fn spot() {
        assert_eq!(spot_name(b"SRR1.5.1"), b"SRR1.5");
        assert_eq!(spot_name(b"SRR1.5"), b"SRR1.5");
        assert_eq!(spot_name(b"SRR1.1"), b"SRR1.1");
    }
}
