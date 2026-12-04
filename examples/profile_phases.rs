//! Developer tool: time each alignment phase on a FASTQ file (single thread).
//! cargo run --release --example profile_phases -- index.sri reads.fq.gz
use sralign::align::*;
use sralign::fastq::FastqReader;
use sralign::index::Index;
use std::time::Instant;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let idx = Index::load(a[1].as_ref(), true).unwrap();
    let mut rdr = FastqReader::new(sralign::fasta::open_maybe_gz(a[2].as_ref()).unwrap());
    let mut reads = Vec::new();
    while let Some(r) = rdr.next_record().unwrap() {
        reads.push(r);
        if reads.len() == 100_000 {
            break;
        }
    }
    let cfg = AlignCfg::new(false, "sensitive").unwrap();
    let stats = Stats::default();
    let t = Instant::now();
    let preps: Vec<Prep> = reads.iter().map(|r| Prep::new(r, &cfg)).collect();
    let t_prep = t.elapsed();
    let t = Instant::now();
    let mut mv = Vec::new();
    let mut nm = 0usize;
    let mut nh = 0usize;
    for p in &preps {
        sralign::minimizer::sketch_vec(&p.seq[0], idx.k, idx.w, &mut mv);
        nm += mv.len();
    }
    let t_sk = t.elapsed();
    let t = Instant::now();
    for p in &preps {
        sralign::minimizer::sketch_vec(&p.seq[0], idx.k, idx.w, &mut mv);
        for m in &mv {
            nh += idx.lookup(m.hash).len();
        }
    }
    let t_lk = t.elapsed();
    println!("sketch {:?} ({} mins) sketch+lookup {:?} ({} hits)", t_sk, nm, t_lk, nh);
    let t = Instant::now();
    let cands: Vec<_> = preps.iter().map(|p| seed_candidates(&idx, p, &cfg.effort)).collect();
    let t_seed = t.elapsed();
    let t = Instant::now();
    let hits: Vec<_> = preps.iter().zip(&cands).map(|(p, c)| extend_cpu(&idx, &cfg, p, c, &stats)).collect();
    let t_ext = t.elapsed();
    let t = Instant::now();
    let recs: Vec<_> = reads.iter().zip(&preps).zip(&hits).filter_map(|((r, p), h)| report_unpaired(&idx, &cfg, r, p, h, &stats)).collect();
    let t_rep = t.elapsed();
    let nc: usize = cands.iter().map(|c| c.len()).sum();
    println!("reads {} cands {} dp_jobs {}", reads.len(), nc, stats.dp_jobs.load(std::sync::atomic::Ordering::Relaxed));
    println!("prep {:?} seed+chain {:?} extend {:?} report {:?} recs {}", t_prep, t_seed, t_ext, t_rep, recs.len());
}
