//! GPU kernel parity test without a GPU: the CUDA source is compiled for the host
//! with g++ (tests/gpu_emulation/harness.cpp) and its outputs are compared with the
//! Rust CPU implementation on real extension jobs. Skipped when g++ is missing.

use sralign::align::{seed_candidates, AlignCfg, DpBackend, Prep};
use sralign::fastq::Read;
use sralign::gpu::{CpuBatchBackend, HostJobs};
use sralign::index::Index;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;

fn rng(s: &mut u64) -> u64 {
    *s ^= *s << 13;
    *s ^= *s >> 7;
    *s ^= *s << 17;
    *s
}

fn put<T: Copy>(out: &mut Vec<u8>, v: &[T]) {
    let bytes = unsafe { std::slice::from_raw_parts(v.as_ptr() as *const u8, std::mem::size_of_val(v)) };
    out.extend_from_slice(&(bytes.len() as u64).to_le_bytes());
    out.extend_from_slice(bytes);
}

fn run_mode(local: bool, dir: &Path, idx: &Index, genome: &[Vec<u8>]) {
    let cfg = AlignCfg::new(local, "sensitive").unwrap();
    let mut seed = 99u64 + local as u64;
    let mut reads = Vec::new();
    for i in 0..300 {
        let c = (rng(&mut seed) % genome.len() as u64) as usize;
        let len = 60 + (rng(&mut seed) % 90) as usize;
        let st = (rng(&mut seed) % (genome[c].len() - len) as u64) as usize;
        let mut s: Vec<u8> = genome[c][st..st + len].to_vec();
        for b in s.iter_mut() {
            if rng(&mut seed).is_multiple_of(40) {
                *b = b"ACGTN"[(rng(&mut seed) % 5) as usize];
            }
        }
        if i % 7 == 0 {
            s.drain(len / 2..len / 2 + 3); // deletion
        }
        if i % 11 == 0 {
            for _ in 0..2 {
                s.insert(len / 3, b'T'); // insertion
            }
        }
        let q: Vec<u8> = (0..s.len()).map(|_| 35 + (rng(&mut seed) % 40) as u8).collect();
        reads.push(Read { name: format!("r{i}").into_bytes(), seq: s, qual: q });
    }
    let preps: Vec<Prep> = reads.iter().map(|r| Prep::new(r, &cfg)).collect();
    let cands: Vec<_> = preps.iter().map(|p| seed_candidates(idx, p, &cfg.effort)).collect();
    let jobs: Vec<_> = preps.iter().zip(&cands).map(|(p, c)| (p, &c[..])).collect();
    let h = HostJobs::build(idx, &jobs);
    assert!(h.n_jobs() > 100, "not enough jobs generated");
    let cpu = CpuBatchBackend.score_batch(idx, &cfg, &jobs).unwrap();

    let sc = &cfg.scoring;
    let mut buf = Vec::new();
    put(&mut buf, &h.reads);
    put(&mut buf, &h.quals);
    put(&mut buf, &h.read_off);
    put(&mut buf, &h.read_len);
    put(&mut buf, idx.refpack());
    put(&mut buf, &h.job_read);
    put(&mut buf, &h.job_nib);
    put(&mut buf, &h.job_clen);
    put(&mut buf, &h.job_ws);
    put(&mut buf, &h.job_w);
    put(&mut buf, &sc.mm_table[..]);
    put(&mut buf, &[sc.ma, sc.np, sc.rdg_open, sc.rdg_ext, sc.rfg_open, sc.rfg_ext, sc.gbar, sc.local as i32]);
    let inp = dir.join(format!("jobs_{local}.bin"));
    let outp = dir.join(format!("out_{local}.bin"));
    std::fs::File::create(&inp).unwrap().write_all(&buf).unwrap();
    let st = Command::new(dir.join("harness")).arg(&inp).arg(&outp).status().unwrap();
    assert!(st.success());
    let raw = std::fs::read(&outp).unwrap();
    let n = h.n_jobs();
    let ints: Vec<i32> = raw.chunks(4).map(|c| i32::from_le_bytes([c[0], c[1], c[2], c[3]])).collect();
    let gpu = h.split(&ints[..n], &ints[n..]);
    let mut compared = 0;
    for (a, b) in cpu.iter().zip(&gpu) {
        assert_eq!(a, b, "GPU kernel and CPU DP disagree (local={local})");
        compared += a.len();
    }
    eprintln!("local={local}: {compared} DP jobs identical between CPU and emulated CUDA kernel");
}

#[test]
fn cuda_kernel_matches_cpu() {
    let dir = std::env::temp_dir().join(format!("sralign_gpu_emu_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let harness = dir.join("harness");
    let src = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/gpu_emulation/harness.cpp");
    match Command::new("g++").args(["-O2", "-std=c++11", "-o"]).arg(&harness).arg(&src).status() {
        Ok(s) if s.success() => {}
        _ => {
            eprintln!("g++ not available: skipping CUDA emulation test");
            return;
        }
    }
    // genome with a repeat so that some reads have several candidates
    let mut seed = 7u64;
    let mut genome: Vec<Vec<u8>> = (0..3).map(|_| (0..20000).map(|_| b"ACGT"[(rng(&mut seed) % 4) as usize]).collect()).collect();
    let rep = genome[0][1000..2500].to_vec();
    genome[1][5000..6500].copy_from_slice(&rep);
    for b in genome[2][100..300].iter_mut() {
        *b = b'N';
    }
    let mut fa = String::new();
    for (i, g) in genome.iter().enumerate() {
        fa += &format!(">c{i}\n{}\n", String::from_utf8_lossy(g));
    }
    std::fs::write(dir.join("g.fa"), fa).unwrap();
    Index::build(&dir.join("g.fa"), &dir.join("g.sri"), 21, 11).unwrap();
    let idx = Index::load(&dir.join("g.sri"), false).unwrap();
    run_mode(false, &dir, &idx, &genome);
    run_mode(true, &dir, &idx, &genome);
    std::fs::remove_dir_all(&dir).ok();
}
