//! Streaming pipeline: [download+decompress+parse] -> [align] -> [encode+compress+write]
//! Three stages connected by bounded channels, so memory stays constant whatever the
//! size of the run and the FASTQ never touches the disk.

use crate::align::{align_paired_batch, align_unpaired_batch, AlignCfg, DpBackend, Stats};
use crate::bam::{AlignmentWriter, Header, SamRec};
use crate::index::Index;
use crate::source::{BatchReader, InputSpec, NET_BYTES};
use anyhow::{anyhow, Context, Result};
use crossbeam_channel::bounded;
use std::io::Write;
use std::sync::atomic::Ordering;
use std::sync::Arc;
use std::time::{Duration, Instant};

pub struct OutputSpec {
    /// path, or "-" for stdout
    pub path: String,
    /// "bam" or "sam"
    pub format: String,
    pub compression: u32,
}

pub struct Job {
    pub input: InputSpec,
    /// read group ID (usually the run accession); None = no RG tag
    pub read_group: Option<String>,
    /// sample name for the @RG SM field (defaults to the read-group ID)
    pub sample: Option<String>,
}

pub struct RunReport {
    pub pair_models: Vec<String>,
    pub stats: Arc<Stats>,
    pub seconds: f64,
    pub records: u64,
    pub net_bytes: u64,
}

fn open_out(spec: &OutputSpec) -> Result<Box<dyn Write + Send>> {
    if spec.path == "-" {
        Ok(Box::new(std::io::BufWriter::with_capacity(1 << 22, std::io::stdout())))
    } else {
        let f = std::fs::File::create(&spec.path).with_context(|| format!("cannot create {}", spec.path))?;
        Ok(Box::new(std::io::BufWriter::with_capacity(1 << 22, f)))
    }
}

/// Align all jobs into a single output file.
pub fn run(
    idx: &Index,
    cfg: &AlignCfg,
    jobs: Vec<Job>,
    out: &OutputSpec,
    batch_size: usize,
    backend: Option<&dyn DpBackend>,
    command_line: &str,
    progress: bool,
    max_reads: u64,
) -> Result<RunReport> {
    let t0 = Instant::now();
    let net0 = NET_BYTES.load(Ordering::Relaxed);
    let stats = Arc::new(Stats::default());
    let header = Header {
        refs: (0..idx.n_chroms()).map(|c| (idx.names[c].clone(), idx.chrom_len(c))).collect(),
        read_groups: jobs
            .iter()
            .filter_map(|j| j.read_group.clone().map(|r| (r.clone(), j.sample.clone().unwrap_or(r))))
            .collect(),
        command_line: command_line.to_string(),
    };
    let writer = AlignmentWriter::new(open_out(out)?, out.format == "bam", out.compression, &header)?;
    let (wtx, wrx) = bounded::<Vec<SamRec>>(1);
    let wthread = std::thread::Builder::new().name("writer".into()).spawn(move || -> Result<u64> {
        let mut w = writer;
        for recs in wrx {
            w.write_batch(&recs)?;
        }
        let n = w.records;
        w.finish()?;
        Ok(n)
    })?;

    let mut last = Instant::now();
    let mut pair_models: Vec<String> = Vec::new();
    // reads (single-end) or pairs (paired-end) still allowed for the current input
    // (run / file / pair of files); 0 = unlimited
    let mut budget: Option<u64>;
    let mut result: Result<()> = Ok(());
    'jobs: for job in jobs {
        budget = if max_reads > 0 { Some(max_reads) } else { None };
        let mut jcfg = cfg.clone();
        jcfg.read_group = job.read_group.clone();
        // reader stage in its own thread (network + gunzip + parse run ahead of alignment)
        let mut reader = match BatchReader::open(&job.input, batch_size) {
            Ok(r) => r,
            Err(e) => {
                result = Err(e);
                break;
            }
        };
        log::info!("aligning {} ({:?}-end)", reader.label, reader.layout);
        let reader_label = reader.label.clone();
        let (btx, brx) = bounded(1);
        let rthread = std::thread::Builder::new().name("reader".into()).spawn(move || -> Result<()> {
            while let Some(b) = reader.next_batch()? {
                if btx.send(b).is_err() {
                    break;
                }
            }
            Ok(())
        })?;
        for mut batch in brx {
            if let Some(b) = budget.as_mut() {
                let n = batch.len() as u64;
                if n >= *b {
                    let keep_pairs = (batch.pairs.len() as u64).min(*b) as usize;
                    batch.pairs.truncate(keep_pairs);
                    let keep_single = (*b - keep_pairs as u64).min(batch.singles.len() as u64) as usize;
                    batch.singles.truncate(keep_single);
                    *b = 0;
                } else {
                    *b -= n;
                }
            }
            let mut recs = Vec::new();
            if !batch.pairs.is_empty() {
                let (r, model) = align_paired_batch(idx, &jcfg, &batch.pairs, backend, &stats);
                recs.extend(r);
                if let Some(pm) = model {
                    // freeze the inferred library model for the rest of this run
                    log::info!("{}: {}", reader_label, pm.describe());
                    jcfg.pair.orient = pm.orient;
                    jcfg.pair.minins = pm.minins;
                    jcfg.pair.maxins = pm.maxins;
                    jcfg.pair.auto_insert = false;
                    jcfg.pair.auto_orient = false;
                    pair_models.push(pm.describe());
                }
            }
            if !batch.singles.is_empty() {
                recs.extend(align_unpaired_batch(idx, &jcfg, &batch.singles, backend, &stats));
            }
            if wtx.send(recs).is_err() {
                result = Err(anyhow!("writer thread terminated"));
                break 'jobs;
            }
            if progress && last.elapsed() > Duration::from_secs(10) {
                last = Instant::now();
                let n = stats.reads.load(Ordering::Relaxed) + 2 * stats.pairs.load(Ordering::Relaxed);
                let el = t0.elapsed().as_secs_f64();
                let mb = (NET_BYTES.load(Ordering::Relaxed) - net0) as f64 / 1e6;
                eprintln!("[sralign] {n} reads aligned, {:.0} reads/s, {mb:.0} MB downloaded ({:.1} MB/s)", n as f64 / el, mb / el);
            }
            if budget == Some(0) {
                // stop downloading: dropping the channel ends the reader thread
                break;
            }
        }
        match rthread.join() {
            Ok(Ok(())) => {}
            Ok(Err(e)) => {
                result = Err(e);
                break;
            }
            Err(_) => {
                result = Err(anyhow!("reader thread panicked"));
                break;
            }
        }
    }
    drop(wtx);
    let records = match wthread.join() {
        Ok(r) => r?,
        Err(_) => return Err(anyhow!("writer thread panicked")),
    };
    result?;
    Ok(RunReport { pair_models, stats, seconds: t0.elapsed().as_secs_f64(), records, net_bytes: NET_BYTES.load(Ordering::Relaxed) - net0 })
}
