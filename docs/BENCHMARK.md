# Benchmark

![overview](benchmark/overview.png)

## Protocol

| | |
|---|---|
| Machine | 2 x86-64 cores, 7 GB of RAM, **no GPU** (so sralign runs on the CPU); every tool uses 2 threads |
| Reference | simulated 20 Mb genome (4 chromosomes, ~5% of repeats with 2% divergence, tandem repeats, N gaps) |
| Reads | 100 bp, ~0.5% quality-dependent substitutions, 0.02% indels, 300 ± 30 bp fragments; 25k to 800k reads (SE) or pairs (PE); true origin encoded in the read name (`scripts/simulate.py`) |
| "SRA / ENA" | local HTTP server (`bench/throttled_server.py`) serving the same reads as FASTQ.gz (ENA format) and as genuine `.sra` files (built with `latf-load` + `kar` from sra-tools 3.4.1). Bandwidth is capped at **20 MB/s per connection** and **100 MB/s in total**, as on a public server: a single curl/wget stream gets 20 MB/s, sralign and curl-pipe get 2 × 20 MB/s in paired-end (one stream per mate), aria2c with 16 connections can reach the 100 MB/s cap |
| Versions | bowtie2 2.5.5, bwa 0.7.19, minimap2 2.31, sra-tools 3.4.1, aria2 1.37.0, pigz 2.8, samtools 1.25 (bioconda / conda-forge), sralign 0.2.0 |
| Metrics | indexes are read once before the timings (warm page cache for every tool); total wall time (download included); peak RAM = sum of the RSS of the process tree, sampled every 50 ms; peak disk = maximum size of the working directory (downloads + FASTQ + BAM, indexes excluded); **accuracy** = fraction of reads whose primary alignment is on the right chromosome and strand, within ±20 bp of the truth; **precision at MAPQ ≥ 10** = fraction correct among alignments with MAPQ ≥ 10 (`scripts/evaluate.py`) |

Pipelines compared (13 in total; output: unsorted BAM in every case):

- **sralign**: `sralign align -1 URL_1.fastq.gz -2 URL_2.fastq.gz` (streaming download and alignment).
- **curl-pipe + bowtie2 / bwa / minimap2**: no intermediate file either; curl streams the FASTQ.gz straight into the aligner through process substitution, e.g. `bwa mem idx <(curl -s URL_1 | pigz -dc) <(curl -s URL_2 | pigz -dc) | samtools view -b`.
- **aria2c + bowtie2 / bwa / minimap2**: the FASTQ.gz files are downloaded with `aria2c -x 16 -s 16 -k 1M -c` (16 connections per file, both files at once), then aligned from disk.
- **fasterq-dump + bowtie2 / bwa / minimap2**: the `.sra` is fetched into fasterq-dump's temporary directory, then `fasterq-dump --split-3` writes FASTQ files, then `bowtie2`, `bwa mem` or `minimap2 -ax sr`, then `samtools view -b`.
- **wget + fasterq-dump + bowtie2 / bwa / minimap2**: the same, but the `.sra` is downloaded explicitly and kept until the end (like `prefetch`).

> Note: in the sandbox used for this benchmark, fasterq-dump has no access to the NCBI network. Its internal download is therefore emulated by a `curl` of the `.sra` into its temporary directory, deleted as soon as the FASTQ files are written. That is the only difference with the `wget` variant: the two families differ only in disk usage.

## Results (800k pairs, 188 MB of FASTQ.gz)

| pipeline | time | peak RAM | peak disk | accuracy | precision MAPQ≥10 |
|---|---:|---:|---:|---:|---:|
| **sralign 0.2** | **18.1 s** | 371 MB | **204 MB** (BAM only) | 97.93% | 99.999% |
| curl-pipe + minimap2 | 18.4 s | 776 MB | 209 MB (BAM only) | 97.92% | 99.996% |
| aria2c + minimap2 | 19.3 s | 757 MB | 396 MB | 97.92% | 99.996% |
| wget + fasterq-dump + minimap2 | 24.1 s | 757 MB | 722 MB | 97.92% | 99.996% |
| fasterq-dump + minimap2 | 25.1 s | 755 MB | 592 MB | 97.92% | 99.996% |
| curl-pipe + bwa | 43.4 s | 327 MB | 208 MB | 97.93% | 99.997% |
| aria2c + bwa | 47.5 s | 304 MB | 395 MB | 97.93% | 99.997% |
| wget + fasterq-dump + bwa | 50.1 s | 374 MB | 721 MB | 97.93% | 99.997% |
| fasterq-dump + bwa | 59.1 s | 374 MB | 595 MB | 97.93% | 99.997% |
| curl-pipe + bowtie2 | 92.0 s | 113 MB | 207 MB | 97.93% | 100.000% |
| aria2c + bowtie2 | 92.0 s | 83 MB | 394 MB | 97.93% | 100.000% |
| fasterq-dump + bowtie2 | 96.5 s | 377 MB | 590 MB | 97.93% | 100.000% |
| wget + fasterq-dump + bowtie2 | 102.3 s | 375 MB | 720 MB | 97.93% | 100.000% |

Single-end (800k reads, 89 MB): sralign 8.0 s; aria2c + minimap2 10.3 s; curl-pipe + minimap2 10.7 s; fasterq-dump + minimap2 12.2 to 12.4 s; bwa and bowtie2 pipelines 20.9 to 28.3 s.

All sizes are in [benchmark/results_table.md](benchmark/results_table.md); raw data in [benchmark/results.jsonl](benchmark/results.jsonl).

**Key points**

- **Time**: sralign is the fastest pipeline at every size, tied with curl-pipe + minimap2 on the two smallest datasets (25k reads/pairs, ≤ 0.8 s). Its lead is clearest in single-end mode (8.0 s against 10.3 s for the best alternative at 800k reads, −22%). In paired-end mode it is 14% faster than curl-pipe + minimap2 at 400k pairs, but the two are within 2% at 800k pairs (18.1 s against 18.4 s). There, downloading 188 MB at 2 × 20 MB/s already takes ~4.7 s and alignment dominates for both.
- **Streaming is what saves disk, not sralign alone**: `curl-pipe` pipelines (process substitution) also write nothing but the BAM, like sralign. They use about half the peak disk of aria2c (FASTQ.gz kept on disk) and 65 to 71% less than fasterq-dump (uncompressed FASTQ, plus the `.sra` for the wget variant).
- **aria2c** (16 connections) downloads faster than a single wget/fasterq-dump stream: with minimap2 it beats the fasterq-dump pipelines (19.3 s against 24 to 25 s at 800k pairs). It is not faster than streaming, though (curl-pipe + minimap2: 18.4 s), because a pipe overlaps download with alignment while aria2c must finish first. It is most useful when the network is the bottleneck. It also doubles the peak disk usage compared with streaming.
- **The aligner matters most for time**: with any download method, bowtie2 pipelines take 92 to 102 s at 800k pairs, bwa 43 to 59 s, minimap2 18 to 25 s. With bowtie2 the download method barely matters; with bwa, piping saves up to 27% (43 s against 59 s for fasterq-dump).
- **RAM**: sralign stays at 130 to 370 MB thanks to its bounded channels, half of minimap2's 760 MB on the largest datasets. bowtie2 uses the least (70 to 115 MB).
- **Accuracy**: identical across download methods for a given aligner (as expected). sralign matches bowtie2 within ±0.05 points and is slightly above minimap2 in single-end mode.

**What sralign adds over `curl | aligner` pipelines.** On speed and disk, a well-chosen pipe gets close (minimap2 with process substitution). sralign's other advantages are not measured by this benchmark:
- it resolves accessions (SRX/PRJNA → runs, layout, URLs) by itself;
- it resumes downloads after network errors, whereas a broken curl pipe silently truncates the input;
- it checks that R1 and R2 stay in sync;
- it writes BAM directly with read groups and a metrics report;
- it uses half of minimap2's RAM.

### Choosing the algorithm: aligners alone (400k reads, no download, 2 threads)

| aligner | SE | PE |
|---|---:|---:|
| bowtie2 | 11.2 s | 38.7 s |
| bwa mem | 10.5 s | 19.9 s |
| minimap2 -ax sr | 3.2 s | 7.1 s |
| sralign 0.1 (bowtie2-style FM-index) | 8.1 s | 16.4 s |
| sralign 0.2 (minimap2-style) | 3.7 s | 7.6 s |

Since minimap2 is clearly the fastest, sralign 0.2 adopts its *seed-chain-extend* design (see [ALGORITHM.md](ALGORITHM.md)). sralign's aligner alone remains ~10% slower than minimap2 (3.7 s against 3.2 s in SE). On the full pipeline, overlapping download with alignment and skipping the disk put it first; minimap2 fed through a pipe comes close in paired-end mode.

## Limitations of this benchmark

- 20 Mb genome: on a human genome, indexes no longer fit in cache and seeding costs more for every tool. The time ratios may change.
- Network emulated locally (20 MB/s per connection, 100 MB/s in total); the real SRA/ENA have other latencies and throughputs. With a slower network per connection, aria2c gains more; with a faster one, aligner speed dominates even more.
- No GPU: CUDA acceleration is not measured here. Its kernel is functionally validated by emulation (`tests/gpu_parity.rs`).
- One repetition per point (`--repeats N` to average).

## Reproduce / run on real data

```bash
pip install matplotlib pysam psutil numpy      # + bowtie2, bwa, minimap2, samtools, sra-tools, aria2c, pigz in the PATH
python bench/run_benchmark.py --workdir /tmp/bench --sizes 25000,50000,100000,200000,400000,800000 --threads 8
python bench/plot.py /tmp/bench/results.jsonl -o docs/benchmark

# real SRA runs (fasterq-dump queries NCBI, wget downloads the .sra from the ODP bucket, sralign reads ENA)
python bench/run_benchmark.py --workdir /tmp/bench_real --reference GRCh38.fa --real SRR390728:pe SRR1553607:pe --threads 16
```
