//! Python bindings (module `sralign._sralign`).

use crate::align::{AlignCfg, DpBackend, Orientation};
use crate::index::Index as IndexCore;
use crate::pipeline::{self, Job, OutputSpec};
use crate::scoring::Func;
use crate::source::{self, InputSpec, Layout};
use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyDict;
use std::path::PathBuf;
use std::sync::atomic::Ordering;
use std::sync::Arc;

fn err<E: std::fmt::Display>(e: E) -> PyErr {
    PyRuntimeError::new_err(format!("{e:#}"))
}

// ----------------------------------------------------------------- logging
struct StderrLogger;
impl log::Log for StderrLogger {
    fn enabled(&self, m: &log::Metadata) -> bool {
        m.level() <= log::max_level()
    }
    fn log(&self, r: &log::Record) {
        if self.enabled(r.metadata()) {
            eprintln!("[sralign {}] {}", r.level().as_str().to_lowercase(), r.args());
        }
    }
    fn flush(&self) {}
}
static LOGGER: StderrLogger = StderrLogger;

#[pyfunction]
fn set_verbosity(level: u8) {
    let _ = log::set_logger(&LOGGER);
    log::set_max_level(match level {
        0 => log::LevelFilter::Error,
        1 => log::LevelFilter::Warn,
        2 => log::LevelFilter::Info,
        _ => log::LevelFilter::Debug,
    });
}

// ----------------------------------------------------------------- index
#[pyfunction]
#[pyo3(signature = (fasta, output, k = 21, w = 11))]
fn build_index(py: Python<'_>, fasta: PathBuf, output: PathBuf, k: usize, w: usize) -> PyResult<()> {
    py.detach(|| IndexCore::build(&fasta, &output, k, w)).map_err(err)
}

#[pyclass(module = "sralign._sralign", frozen)]
struct Index {
    inner: Arc<IndexCore>,
    path: String,
}

#[pymethods]
impl Index {
    #[new]
    #[pyo3(signature = (path, preload = false))]
    fn new(py: Python<'_>, path: PathBuf, preload: bool) -> PyResult<Self> {
        let p = path.clone();
        let idx = py.detach(move || IndexCore::load(&p, preload)).map_err(err)?;
        Ok(Index { inner: Arc::new(idx), path: path.display().to_string() })
    }
    #[getter]
    fn names(&self) -> Vec<String> {
        self.inner.names.clone()
    }
    #[getter]
    fn lengths(&self) -> Vec<u64> {
        (0..self.inner.n_chroms()).map(|c| self.inner.chrom_len(c)).collect()
    }
    #[getter]
    fn size_bytes(&self) -> u64 {
        self.inner.size_bytes()
    }
    #[getter]
    fn k(&self) -> usize {
        self.inner.k
    }
    #[getter]
    fn w(&self) -> usize {
        self.inner.w
    }
    fn __repr__(&self) -> String {
        format!("Index('{}', {} sequences, k={}, w={})", self.path, self.inner.n_chroms(), self.inner.k, self.inner.w)
    }
}

// ----------------------------------------------------------------- accession resolution
#[pyfunction]
#[pyo3(signature = (accession, ena_base = None))]
fn resolve<'py>(py: Python<'py>, accession: String, ena_base: Option<String>) -> PyResult<Vec<Bound<'py, PyDict>>> {
    let runs = py.detach(|| source::resolve_ena(&accession, ena_base.as_deref())).map_err(err)?;
    runs.into_iter()
        .map(|r| {
            let d = PyDict::new(py);
            d.set_item("run", r.run)?;
            d.set_item("layout", if r.layout == Layout::Paired { "paired" } else { "single" })?;
            d.set_item("urls", r.urls)?;
            d.set_item("md5", r.md5)?;
            d.set_item("read_count", r.read_count)?;
            d.set_item("bytes", r.bytes)?;
            Ok(d)
        })
        .collect()
}

// ----------------------------------------------------------------- GPU
#[pyfunction]
#[pyo3(signature = (index, device = 0))]
fn gpu_probe(py: Python<'_>, index: &Index, device: usize) -> (bool, String) {
    let idx = index.inner.clone();
    py.detach(move || {
        let cfg = AlignCfg::new(false, "sensitive").unwrap();
        match crate::gpu::try_backend(&idx, &cfg, device) {
            Ok(b) => (true, b.name()),
            Err(e) => (false, e),
        }
    })
}

#[pyfunction]
fn cuda_compiled() -> bool {
    crate::gpu::compiled_with_cuda()
}

// ----------------------------------------------------------------- align
fn parse_input(d: &Bound<'_, PyDict>) -> PyResult<(InputSpec, Option<String>)> {
    let get = |k: &str| -> PyResult<Option<String>> {
        match d.get_item(k)? {
            Some(v) if !v.is_none() => Ok(Some(v.extract::<String>()?)),
            _ => Ok(None),
        }
    };
    let kind = get("type")?.ok_or_else(|| PyValueError::new_err("input without 'type'"))?;
    let rg = get("rg")?;
    let need = |k: &str| -> PyResult<String> { get(k)?.ok_or_else(|| PyValueError::new_err(format!("input missing '{k}'"))) };
    let spec = match kind.as_str() {
        "single" => InputSpec::Single(need("r1")?, get("md5_1")?),
        "paired" => InputSpec::Paired(need("r1")?, need("r2")?, get("md5_1")?, get("md5_2")?),
        "interleaved" => InputSpec::Interleaved(need("r1")?, get("md5_1")?),
        "sra" => InputSpec::SraTools {
            accession: need("accession")?,
            tool: get("tool")?.unwrap_or_else(|| "fastq-dump".into()),
            layout: Layout::parse(&get("layout")?.unwrap_or_else(|| "auto".into())).map_err(err)?,
            extra: match d.get_item("extra")? {
                Some(v) if !v.is_none() => v.extract::<Vec<String>>()?,
                _ => vec![],
            },
        },
        other => return Err(PyValueError::new_err(format!("unknown input type '{other}'"))),
    };
    Ok((spec, rg))
}

#[pyfunction]
#[pyo3(signature = (
    index, inputs, output, *, format = "bam".to_string(), compression = 4,
    local = false, preset = "sensitive".to_string(),
    max_occ = None, max_fail = None, max_ext = None, chain_ratio = None,
    score_min = None, ma = None, mp = None, np = None, rdg = None, rfg = None, max_band = 32,
    minins = None, maxins = None, orientation = "auto".to_string(), no_mixed = false, no_discordant = false,
    no_unal = false, threads = 0, batch_size = 32768, gpu = "auto".to_string(), device = 0,
    progress = true, command_line = "sralign".to_string(), max_reads = 0
))]
#[allow(clippy::too_many_arguments)]
fn align<'py>(
    py: Python<'py>,
    index: &Index,
    inputs: Vec<Bound<'py, PyDict>>,
    output: String,
    format: String,
    compression: u32,
    local: bool,
    preset: String,
    max_occ: Option<usize>,
    max_fail: Option<usize>,
    max_ext: Option<usize>,
    chain_ratio: Option<f32>,
    score_min: Option<String>,
    ma: Option<i32>,
    mp: Option<(i32, i32)>,
    np: Option<i32>,
    rdg: Option<(i32, i32)>,
    rfg: Option<(i32, i32)>,
    max_band: usize,
    minins: Option<i64>,
    maxins: Option<i64>,
    orientation: String,
    no_mixed: bool,
    no_discordant: bool,
    no_unal: bool,
    threads: usize,
    batch_size: usize,
    gpu: String,
    device: usize,
    progress: bool,
    command_line: String,
    max_reads: u64,
) -> PyResult<Bound<'py, PyDict>> {
    let mut cfg = AlignCfg::new(local, &preset).map_err(PyValueError::new_err)?;
    if let Some(v) = max_occ {
        cfg.effort.max_occ = v.max(1);
    }
    if let Some(v) = max_fail {
        cfg.effort.max_fail = v.max(1);
    }
    if let Some(v) = chain_ratio {
        cfg.effort.chain_ratio = v.clamp(0.0, 1.0);
    }
    if let Some(v) = max_ext {
        cfg.effort.max_ext = v.max(1);
    }
    let sc = &mut cfg.scoring;
    if let Some(v) = score_min {
        sc.score_min = Func::parse(&v).map_err(PyValueError::new_err)?;
    }
    if let Some(v) = ma {
        if local {
            sc.ma = v;
        }
    }
    if let Some((mx, mn)) = mp {
        sc.mp_max = mx;
        sc.mp_min = mn;
    }
    if let Some(v) = np {
        sc.np = v;
    }
    if let Some((o, e)) = rdg {
        sc.rdg_open = o;
        sc.rdg_ext = e;
    }
    if let Some((o, e)) = rfg {
        sc.rfg_open = o;
        sc.rfg_ext = e;
    }
    sc.rebuild();
    cfg.max_band = max_band.clamp(1, crate::gpu::MAX_W);
    // -I / -X / orientation not given: inferred from the first batch of pairs
    cfg.pair.auto_insert = minins.is_none() && maxins.is_none();
    cfg.pair.minins = minins.unwrap_or(0);
    cfg.pair.maxins = maxins.unwrap_or(500);
    cfg.pair.auto_orient = orientation == "auto";
    cfg.pair.orient = match orientation.as_str() {
        "auto" => Orientation::FR,
        "fr" => Orientation::FR,
        "rf" => Orientation::RF,
        "ff" => Orientation::FF,
        _ => return Err(PyValueError::new_err("orientation must be auto, fr, rf or ff")),
    };
    cfg.pair.no_mixed = no_mixed;
    cfg.pair.no_discordant = no_discordant;
    cfg.no_unal = no_unal;
    if format != "bam" && format != "sam" {
        return Err(PyValueError::new_err("format must be 'bam' or 'sam'"));
    }
    let mut jobs = Vec::new();
    for d in &inputs {
        let (input, read_group) = parse_input(d)?;
        let sample = match d.get_item("sm")? {
            Some(v) if !v.is_none() => Some(v.extract::<String>()?),
            _ => None,
        };
        jobs.push(Job { input, read_group, sample });
    }
    let out = OutputSpec { path: output, format, compression: compression.min(9) };
    let idx = index.inner.clone();
    let report = py
        .detach(move || -> anyhow::Result<(pipeline::RunReport, String)> {
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build()?;
            pool.install(|| {
                let backend: Option<Box<dyn DpBackend>> = match gpu.as_str() {
                    "off" | "no" | "false" | "cpu" => None,
                    // batch CPU backend with the exact GPU job semantics (testing)
                    "emulate" => Some(Box::new(crate::gpu::CpuBatchBackend) as Box<dyn DpBackend>),
                    g => match crate::gpu::try_backend(&idx, &cfg, device) {
                        Ok(b) => Some(b),
                        Err(e) => {
                            if g == "on" || g == "yes" || g == "true" || g == "force" {
                                anyhow::bail!("GPU requested but unavailable: {e}");
                            }
                            log::info!("GPU not used: {e}");
                            None
                        }
                    },
                };
                let bname = backend.as_ref().map(|b| b.name()).unwrap_or_else(|| "CPU".into());
                let r = pipeline::run(&idx, &cfg, jobs, &out, batch_size.max(1), backend.as_deref(), &command_line, progress, max_reads)?;
                Ok((r, bname))
            })
        })
        .map_err(err)?;
    let (r, bname) = report;
    let d = PyDict::new(py);
    let s = &r.stats;
    let g = |a: &std::sync::atomic::AtomicU64| a.load(Ordering::Relaxed);
    d.set_item("summary", s.summary())?;
    d.set_item("seconds", r.seconds)?;
    d.set_item("records", r.records)?;
    d.set_item("net_bytes", r.net_bytes)?;
    d.set_item("reads", g(&s.reads))?;
    d.set_item("pairs", g(&s.pairs))?;
    d.set_item("dp_jobs", g(&s.dp_jobs))?;
    d.set_item("backend", bname)?;
    d.set_item("pair_models", r.pair_models.clone())?;
    Ok(d)
}

#[pymodule]
fn _sralign(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add_class::<Index>()?;
    m.add_function(wrap_pyfunction!(build_index, m)?)?;
    m.add_function(wrap_pyfunction!(resolve, m)?)?;
    m.add_function(wrap_pyfunction!(align, m)?)?;
    m.add_function(wrap_pyfunction!(gpu_probe, m)?)?;
    m.add_function(wrap_pyfunction!(cuda_compiled, m)?)?;
    m.add_function(wrap_pyfunction!(set_verbosity, m)?)?;
    Ok(())
}
