//! Optional CUDA backend for the extension (dynamic programming) step.
//!
//! Built with `--features cuda`. The CUDA driver and NVRTC are loaded dynamically at
//! runtime (cudarc `dynamic-loading`), so the same wheel runs on machines without a
//! GPU: `GpuBackend::try_new` simply returns an error and sralign uses the CPU.

use crate::align::{AlignCfg, Cand, DpBackend, Prep};
use crate::dp::ScoreHit;
use crate::index::Index;

pub const KERNEL_SRC: &str = include_str!("kernels.cu");
pub const MAX_W: usize = 64;

/// Host-side job description shared by the GPU path and the CPU parity checker.
#[derive(Default)]
pub struct HostJobs {
    pub reads: Vec<u8>,
    pub quals: Vec<u8>,
    pub read_off: Vec<u64>,
    pub read_len: Vec<i32>,
    pub job_read: Vec<u32>,
    pub job_nib: Vec<u64>,
    pub job_clen: Vec<i64>,
    pub job_ws: Vec<i64>,
    pub job_w: Vec<i32>,
    /// (first job, number of jobs) per input read
    pub spans: Vec<(usize, usize)>,
}

impl HostJobs {
    pub fn build(idx: &Index, jobs: &[(&Prep, &[Cand])]) -> HostJobs {
        let mut h = HostJobs::default();
        for (pi, (p, cands)) in jobs.iter().enumerate() {
            for s in 0..2 {
                h.read_off.push(h.reads.len() as u64);
                h.read_len.push(p.seq[s].len() as i32);
                h.reads.extend_from_slice(&p.seq[s]);
                h.quals.extend_from_slice(&p.qual[s]);
            }
            let first = h.job_read.len();
            for c in cands.iter() {
                let w = p.w.min(MAX_W);
                h.job_read.push((2 * pi + c.strand as usize) as u32);
                h.job_nib.push(idx.chrom_nib(c.chrom as usize));
                h.job_clen.push(idx.chrom_len(c.chrom as usize) as i64);
                h.job_ws.push(c.diag - w as i64);
                h.job_w.push(w as i32);
            }
            h.spans.push((first, cands.len()));
        }
        h
    }

    pub fn n_jobs(&self) -> usize {
        self.job_read.len()
    }

    /// Convert flat kernel outputs into per-read results.
    pub fn split(&self, score: &[i32], end: &[i32]) -> Vec<Vec<Option<ScoreHit>>> {
        self.spans
            .iter()
            .map(|&(f, n)| {
                (f..f + n)
                    .map(|j| if end[j] < 0 { None } else { Some(ScoreHit { score: score[j], ref_end: end[j] as usize }) })
                    .collect()
            })
            .collect()
    }
}

#[cfg(all(feature = "cuda", not(target_os = "macos")))]
mod imp {
    use super::*;
    use anyhow::{anyhow, Result};
    use cudarc::driver::{CudaContext, CudaFunction, CudaSlice, CudaStream, DeviceRepr, LaunchConfig, PushKernelArg};
    use std::sync::{Arc, Mutex};

    #[repr(C)]
    #[derive(Clone, Copy, Debug)]
    pub struct DpParams {
        pub ma: i32,
        pub np: i32,
        pub rdg_open: i32,
        pub rdg_ext: i32,
        pub rfg_open: i32,
        pub rfg_ext: i32,
        pub gbar: i32,
        pub local: i32,
    }
    unsafe impl DeviceRepr for DpParams {}

    pub struct GpuBackend {
        _ctx: Arc<CudaContext>,
        stream: Arc<CudaStream>,
        func: CudaFunction,
        refpack: CudaSlice<u64>,
        mm: CudaSlice<i32>,
        params: DpParams,
        name: String,
        lock: Mutex<()>,
    }

    fn libs_present() -> bool {
        std::panic::catch_unwind(|| unsafe { cudarc::driver::sys::is_culib_present() && cudarc::nvrtc::sys::is_culib_present() })
            .unwrap_or(false)
    }

    impl GpuBackend {
        pub fn try_new(idx: &Index, cfg: &AlignCfg, device: usize) -> Result<GpuBackend> {
            if !libs_present() {
                return Err(anyhow!("CUDA driver / NVRTC libraries not found"));
            }
            let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| Self::init(idx, cfg, device)));
            match r {
                Ok(x) => x,
                Err(_) => Err(anyhow!("CUDA initialisation panicked")),
            }
        }

        fn init(idx: &Index, cfg: &AlignCfg, device: usize) -> Result<GpuBackend> {
            let ctx = CudaContext::new(device).map_err(|e| anyhow!("cuInit/device {device}: {e:?}"))?;
            let name = ctx.name().unwrap_or_else(|_| "CUDA device".into());
            let mem = ctx.total_mem().unwrap_or(0);
            let ptx = cudarc::nvrtc::compile_ptx(KERNEL_SRC).map_err(|e| anyhow!("NVRTC compilation failed: {e:?}"))?;
            let module = ctx.load_module(ptx).map_err(|e| anyhow!("{e:?}"))?;
            let func = module.load_function("banded_dp_score").map_err(|e| anyhow!("{e:?}"))?;
            let stream = ctx.default_stream();
            let refpack = stream.clone_htod(idx.refpack()).map_err(|e| anyhow!("uploading reference: {e:?}"))?;
            let sc = &cfg.scoring;
            let mm = stream.clone_htod(&sc.mm_table[..]).map_err(|e| anyhow!("{e:?}"))?;
            let params = DpParams {
                ma: sc.ma,
                np: sc.np,
                rdg_open: sc.rdg_open,
                rdg_ext: sc.rdg_ext,
                rfg_open: sc.rfg_open,
                rfg_ext: sc.rfg_ext,
                gbar: sc.gbar,
                local: sc.local as i32,
            };
            log::info!(
                "GPU: {name} ({:.1} GiB), reference uploaded ({:.1} MiB)",
                mem as f64 / (1u64 << 30) as f64,
                (idx.refpack().len() * 8) as f64 / (1u64 << 20) as f64
            );
            Ok(GpuBackend { _ctx: ctx, stream, func, refpack, mm, params, name, lock: Mutex::new(()) })
        }

        fn run(&self, h: &HostJobs) -> Result<(Vec<i32>, Vec<i32>)> {
            let n = h.n_jobs();
            if n == 0 {
                return Ok((vec![], vec![]));
            }
            let _g = self.lock.lock().unwrap();
            let s = &self.stream;
            let e = |e: cudarc::driver::DriverError| anyhow!("{e:?}");
            let reads = s.clone_htod(&h.reads).map_err(e)?;
            let quals = s.clone_htod(&h.quals).map_err(e)?;
            let read_off = s.clone_htod(&h.read_off).map_err(e)?;
            let read_len = s.clone_htod(&h.read_len).map_err(e)?;
            let job_read = s.clone_htod(&h.job_read).map_err(e)?;
            let job_nib = s.clone_htod(&h.job_nib).map_err(e)?;
            let job_clen = s.clone_htod(&h.job_clen).map_err(e)?;
            let job_ws = s.clone_htod(&h.job_ws).map_err(e)?;
            let job_w = s.clone_htod(&h.job_w).map_err(e)?;
            let mut out_score = s.alloc_zeros::<i32>(n).map_err(e)?;
            let mut out_end = s.alloc_zeros::<i32>(n).map_err(e)?;
            let n_i32 = n as i32;
            let threads = 128u32;
            let cfg = LaunchConfig { grid_dim: ((n as u32).div_ceil(threads), 1, 1), block_dim: (threads, 1, 1), shared_mem_bytes: 0 };
            let mut b = s.launch_builder(&self.func);
            b.arg(&reads)
                .arg(&quals)
                .arg(&read_off)
                .arg(&read_len)
                .arg(&self.refpack)
                .arg(&job_read)
                .arg(&job_nib)
                .arg(&job_clen)
                .arg(&job_ws)
                .arg(&job_w)
                .arg(&self.mm)
                .arg(&self.params)
                .arg(&n_i32)
                .arg(&mut out_score)
                .arg(&mut out_end);
            unsafe { b.launch(cfg) }.map_err(e)?;
            let sc = s.clone_dtoh(&out_score).map_err(e)?;
            let en = s.clone_dtoh(&out_end).map_err(e)?;
            Ok((sc, en))
        }
    }

    impl DpBackend for GpuBackend {
        fn name(&self) -> String {
            format!("CUDA ({})", self.name)
        }
        fn score_batch(&self, idx: &Index, _cfg: &AlignCfg, jobs: &[(&Prep, &[Cand])]) -> Result<Vec<Vec<Option<ScoreHit>>>> {
            let h = HostJobs::build(idx, jobs);
            let (s, e) = self.run(&h)?;
            Ok(h.split(&s, &e))
        }
    }
}

#[cfg(all(feature = "cuda", not(target_os = "macos")))]
pub use imp::GpuBackend;

/// Is this build compiled with CUDA support?
pub fn compiled_with_cuda() -> bool {
    cfg!(all(feature = "cuda", not(target_os = "macos")))
}

/// Try to create a GPU backend. Returns None (with a reason) when unavailable.
pub fn try_backend(idx: &Index, cfg: &AlignCfg, device: usize) -> Result<Box<dyn DpBackend>, String> {
    #[cfg(all(feature = "cuda", not(target_os = "macos")))]
    {
        GpuBackend::try_new(idx, cfg, device).map(|g| Box::new(g) as Box<dyn DpBackend>).map_err(|e| e.to_string())
    }
    #[cfg(not(all(feature = "cuda", not(target_os = "macos"))))]
    {
        let _ = (idx, cfg, device);
        Err("sralign was built without the 'cuda' feature".into())
    }
}

/// CPU implementation of the batch kernel with the exact GPU job semantics
/// (used as reference in parity tests and as a batch CPU backend).
pub struct CpuBatchBackend;

impl DpBackend for CpuBatchBackend {
    fn name(&self) -> String {
        "CPU-batch".into()
    }
    fn score_batch(&self, idx: &Index, cfg: &AlignCfg, jobs: &[(&Prep, &[Cand])]) -> anyhow::Result<Vec<Vec<Option<ScoreHit>>>> {
        use rayon::prelude::*;
        Ok(jobs
            .par_iter()
            .map(|(p, cands)| {
                let mut buf = crate::dp::DpBuf::default();
                let mut win = Vec::new();
                cands
                    .iter()
                    .map(|c| {
                        let w = p.w.min(MAX_W);
                        idx.fill_window(c.chrom as usize, c.diag - w as i64, p.len() + 2 * w, &mut win);
                        let s = c.strand as usize;
                        crate::dp::dp_score(&cfg.scoring, &p.seq[s], &p.qual[s], &win, w, &mut buf)
                    })
                    .collect()
            })
            .collect())
    }
}
