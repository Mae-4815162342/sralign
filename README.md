# sralign

**Download and align at the same time.** `sralign` reads sequencing data straight from SRA/ENA (or any FASTQ URL or file) and aligns it on the fly to a reference genome, batch by batch, without ever writing FASTQ files to disk. Only the final BAM takes up space.

- Aligner written in **Rust**. The algorithm follows **minimap2**, the fastest of the three aligners we compared (bowtie2, bwa, minimap2; see [docs/ALGORITHM.md](https://github.com/Mae-4815162342/sralign/blob/main/docs/ALGORITHM.md)): minimizer index, anchor chaining, then banded affine-gap DP extension, with bowtie2's scoring, presets and MAPQ model
- Extension step accelerated with **CUDA** (kernel compiled at runtime by NVRTC), with automatic fallback to the CPU when no GPU is available
- **Single-end** and **paired-end** support. For paired-end data, R1 and R2 are decompressed by two threads and read in lockstep, batch by batch, so that mate *i* of R1 is always aligned together with mate *i* of R2. Pairing follows: concordance checks (`--fr/--rf/--ff`, `-I/-X`, inferred from the data by default) and *mate rescue*
- **Safe streaming**: downloads resume automatically after network errors; at each resume, the overlap with the data already received is checked, and at the end of each file the MD5 published by ENA is verified. A server that resumes at the wrong offset is detected, and the file is re-downloaded instead of being silently corrupted
- Installable with **pip**, usable from the **command line** or from **Python**

![How sralign works](https://raw.githubusercontent.com/Mae-4815162342/sralign/main/docs/sralign_overview.png)

*Inputs on the left, outputs on the right. The three stages run concurrently and are connected by bounded channels, so memory stays constant whatever the size of the run. Vector version: [docs/sralign_overview.svg](https://github.com/Mae-4815162342/sralign/blob/main/docs/sralign_overview.svg).*

## Installation

```bash
pip install sralign      # prebuilt wheels: Linux (x86_64, aarch64), macOS (Intel, Apple Silicon), Windows
# from source (requires Rust ≥ 1.87: https://rustup.rs):
pip install .
# or, for development:
pip install maturin && maturin develop --release
```

CUDA support is always compiled in: the NVIDIA driver library (`libcuda`) and NVRTC (`libnvrtc`, shipped with the CUDA Toolkit or the `nvidia-cuda-nvrtc-cu12` pip package) are loaded **at runtime**. The same wheel therefore works with or without a GPU. To check:

```bash
sralign gpu-info -x genome.sri
```

`sra-tools` (`fastq-dump`) is **optional**: by default, reads are streamed over HTTPS from ENA, which mirrors SRA.

## Usage

### 1. Index the genome (once)

```bash
sralign index GRCh38.fa.gz -o GRCh38.sri          # -k 21 -w 11 by default (= minimap2 -x sr)
```

### 2. Align directly from SRA

```bash
# one run: single/paired layout is detected automatically
sralign align -x GRCh38.sri --sra SRR390728 -o SRR390728.bam

# an experiment, sample or project: one BAM per run
sralign align -x GRCh38.sri --sra SRX079566 PRJNA257197 --outdir bams/ -p 16

# merge everything into a single BAM (one @RG per run)
sralign align -x GRCh38.sri --sra SRX079566 --merge -o SRX079566.bam

# go through sra-tools instead of ENA (fastq-dump --stdout, still no intermediate file)
sralign align -x GRCh38.sri --sra SRR390728 --source sra-tools

# SAM on stdout, to sort on the fly
sralign align -x GRCh38.sri --sra SRR390728 -o - | samtools sort -@4 -o SRR390728.sorted.bam

# quick test on the first 100,000 reads/pairs of a run
sralign align -x GRCh38.sri --sra SRR390728 --max-reads 100000 -o test.bam
```

To see what will be downloaded:

```bash
sralign resolve SRX079566
# query      run        layout  reads     bytes      urls
# SRX079566  SRR390728  paired  7178576   ...        https://ftp.sra.ebi.ac.uk/.../SRR390728_1.fastq.gz;..._2.fastq.gz
```

### 3. FASTQ files or URLs

```bash
sralign align -x ref.sri -1 R1.fq.gz -2 R2.fq.gz -o sample.bam        # paired
sralign align -x ref.sri -U reads.fq.gz -o sample.bam                 # single
sralign align -x ref.sri -1 https://.../x_1.fastq.gz -2 https://.../x_2.fastq.gz -o x.bam
cat reads.fq | sralign align -x ref.sri -U - -o -                     # stdin → stdout
```

`--read-group ID…` (one ID per file or per pair) and `--sample NAME` (the `SM` field) set the read groups of local inputs.

### 4. A whole folder of local data

`scripts/align_local.py` aligns every FASTQ (and `.sra` file) of a folder in one command:

```bash
python scripts/align_local.py -r genome.fa.gz -i fastq/ -o bams/ -t 16 --sort
python scripts/align_local.py -x genome.sri -i fastq/ -o bams/ --sort -- --very-sensitive -X 800   # sralign options after --
```

The script:
- recognises R1/R2 pairs whatever the naming convention (`_R1/_R2`, `_1/_2`, Illumina `_S1_L001_R1_001`…);
- merges the sequencing lanes of a sample into a single BAM, with one `@RG` per lane and `SM` = the sample;
- builds the index on first use;
- sorts and indexes the BAMs with samtools (`--sort`);
- skips samples that are already done, so it can be restarted after an interruption;
- writes `summary.tsv`: reads, alignment rate, concordant pairs and library model, per sample.

`--dry-run` shows what would be done without running anything.

### 5. A list of remote data (SRA/ENA, URLs)

`scripts/align_remote.py` is the counterpart for remote data. It takes accessions or URLs, on the command line or in a file, and aligns them by streaming: only the BAMs are written to disk.

```bash
python scripts/align_remote.py -r genome.fa.gz -a SRR390728 SRX079566 PRJNA257197 -o bams/ -t 16 --sort
python scripts/align_remote.py -x genome.sri -l SraRunTable.csv -o bams/ --jobs 2     # list exported from NCBI
python scripts/align_remote.py -x genome.sri -l accessions.txt --dry-run              # plan + volume to stream
```

The list can take several forms:
- one accession per line;
- `accession  sample_name`;
- `name  URL_R1  [URL_R2]`;
- a NCBI `SraRunTable.csv` or an ENA TSV export.

`--group-by` chooses how runs are grouped into BAMs:
- `run`: one BAM per run;
- `query`: all runs of an SRX or PRJNA accession together;
- `name`: by sample name, the default when the list contains names.

In a merged BAM, each run keeps its own `@RG`, and `SM` is the group name.

As for local data, the script sorts and indexes the BAMs, skips those already done so it can resume, and writes `summary.tsv`. It also adds:
- the downloaded volume in the summary;
- automatic retries after network failures (`--retries`);
- several runs in parallel (`--jobs`);
- `--max-reads` for a quick test (counted per run).

### Alignment options (bowtie2-compatible)

| option | default | role |
|---|---|---|
| `--end-to-end` / `--local` | end-to-end | alignment mode |
| `--very-fast`, `--fast`, `--sensitive`, `--very-sensitive` (and `-local`) | `--sensitive` | effort presets (`-D`, `--max-occ`, `--max-ext`, `--chain-ratio`) |
| `-D`, `--max-occ`, `--max-ext`, `--chain-ratio` | per preset | tolerated failed extensions, filter for repetitive minimizers, number of chains extended |
| `--score-min`, `--mp`, `--np`, `--rdg`, `--rfg`, `--ma` | bowtie2 | scoring function |
| `-I/--minins`, `-X/--maxins`, `--fr/--rf/--ff` | inferred from the data | paired-end constraints: without these options, mate orientation and the fragment-length range are estimated on the first batch (as bwa/minimap2 do) and printed in the log |
| `--no-mixed`, `--no-discordant`, `--no-unal` | | as in bowtie2 |
| `-p` | all cores | threads |
| `--gpu auto/on/off` | auto | GPU usage |
| `--batch-size` | 32768 | reads (or pairs) per batch |
| `--max-reads` | 0 (all) | stop after N reads/pairs per input run or file |

Output tags are bowtie2's: `AS:i`, `XS:i`, `NM:i`, `MD:Z`, `YS:i`, `YT:Z` (UU/CP/DP/UP), plus `RG:Z` for SRA runs. A bowtie2-style summary is written to stderr, and `--metrics run.json` writes a JSON report.

### Python API

```python
import sralign
sralign.build_index("genome.fa.gz", "genome.sri")
idx = sralign.Index("genome.sri")
for run in sralign.resolve("SRX079566"):
    inp = {"type": "paired", "r1": run["urls"][0], "r2": run["urls"][1], "rg": run["run"]} \
          if run["layout"] == "paired" else {"type": "single", "r1": run["urls"][0], "rg": run["run"]}
    rep = sralign.align(idx, [inp], f"{run['run']}.bam", threads=16, gpu="auto")
    print(rep["summary"])
```

## Algorithm (summary)

Details, and why minimap2's design was chosen, in [docs/ALGORITHM.md](https://github.com/Mae-4815162342/sralign/blob/main/docs/ALGORITHM.md). In short: seeding and chaining come from minimap2, extension and scoring from bowtie2.

1. **Index**: canonical (w,k) minimizers of the reference (minimap2's invertible hash), stored in a bucketed hash table (32-bit keys, positions stored inline), plus the reference at 4 bits per base. The file is memory-mapped (`mmap`). Building is very fast (0.6 s for 20 Mb).
2. **Anchors**: the read's minimizers are computed, and every match in the table gives an anchor. Over-represented minimizers are skipped (`--max-occ`), with a rescue path for fully repetitive reads.
3. **Chaining**: minimap2's dynamic programming (gap cost `0.01·k·|d| + 0.5·log2|d|`). Chains scoring at least `--chain-ratio` × the best score become candidates.
4. **Extension**: an ungapped alignment on the chain diagonal is tried first and accepted when it is provably optimal, which avoids the DP for more than 80% of reads. Otherwise, a banded Gotoh DP with bowtie2 scoring runs on the CPU or GPU (`banded_dp_score` kernel), stopping after `-D` failed extensions.
5. **Reporting**: MAPQ from bowtie2's V2 model. For paired-end data: library model inferred from the data, concordant pairs, mate rescue, discordant pairs.

## Benchmark

`bench/run_benchmark.py` compares sralign with 12 pipelines: 4 download methods, each combined with bowtie2, bwa and minimap2.
- `curl` streamed directly into the aligner (`<(curl …)`);
- `aria2c -x 16` download, then alignment;
- `fasterq-dump`;
- `wget` of the `.sra` + `fasterq-dump`.

For each dataset size and layout, it measures wall time, peak RAM, peak disk usage and accuracy. `bench/plot.py` draws the curves. Results and protocol: [docs/BENCHMARK.md](https://github.com/Mae-4815162342/sralign/blob/main/docs/BENCHMARK.md).

![benchmark](https://raw.githubusercontent.com/Mae-4815162342/sralign/main/docs/benchmark/overview.png)

On 800k read pairs (simulated 20 Mb genome, 20 MB/s per connection, 2 cores, no GPU), sralign takes **18.1 s**:
- **minimap2 pipelines:** 18.4 s when fed through a pipe (`<(curl …)`), 19.3 s after an aria2c download, 24 to 25 s with fasterq-dump;
- **bwa pipelines:** 43 to 59 s;
- **bowtie2 pipelines:** 92 to 102 s.

sralign leads more clearly in single-end mode (8.0 s against 10.3 s for the best alternative). Like the `curl | aligner` pipes, it only writes the BAM: its peak disk usage is **204 MB**, against 394 to 396 MB for aria2c and 590 to 722 MB for fasterq-dump. Its accuracy matches bowtie2's.

```bash
pip install matplotlib pysam psutil numpy
# simulated data (ground truth), local bandwidth-capped HTTP server standing in for SRA/ENA
python bench/run_benchmark.py --workdir /tmp/bench --sizes 25000,50000,100000,200000,400000
# real runs (network required; no ground truth → agreement with bowtie2)
python bench/run_benchmark.py --workdir /tmp/bench_real --reference GRCh38.fa --real SRR390728:pe SRR1553607:pe
python bench/plot.py /tmp/bench/results.jsonl -o docs/benchmark
```

## Known limitations

- One alignment reported per read (no `-k`/`-a`); BAM output is unsorted (use `samtools sort`, possibly piped with `-o -`).
- In-memory index build: estimated at ~15 GB of RAM for the human genome, for an index of ~7 GB (comparable to minimap2's). Indexes from v0.1 (FM-index) must be rebuilt.
- The CUDA kernel is checked in CI by host emulation (the same source compiled with g++, results compared bit for bit with the CPU), but it has not yet been timed on a real GPU. Only extensions that need a DP (those failing the fast path) are offloaded to the GPU; minimizers and chaining stay on the CPU.
- `--source ena` depends on ENA having the FASTQ files (almost all public SRA runs). Otherwise, `--source auto` falls back to `fastq-dump`.

## Testing on your own data

`tests/real_data/test_real_sra.py` runs a battery of tests on a real run and a real genome. By default it uses E. coli REL606 and run SRR2584863. Just change `SRA_ACCESSION` and `REFERENCE` at the top of the file, or use environment variables:

```bash
pip install sralign pytest pysam
SRALIGN_TEST_ACCESSION=SRR390728 SRALIGN_TEST_REFERENCE=/data/GRCh38.fa.gz pytest tests/real_data -v
```

Only the first 20,000 reads or pairs are downloaded (`SRALIGN_TEST_MAX_READS`). The tests check:
- indexing (cached in `~/.cache/sralign-tests`) and accession resolution;
- BAM validity and alignment rate;
- single/paired-end consistency, tags and MAPQs;
- that no FASTQ is written to disk;
- when installed: agreement with minimap2, the sra-tools path and GPU/CPU parity.

## Publishing to PyPI

The `.github/workflows/release.yml` workflow builds the following wheels, plus the sdist:
- Linux x86_64 and aarch64 (manylinux_2_28), and musllinux;
- macOS Apple Silicon and Intel;
- Windows x64 (best effort: a failure does not block the release).

It then publishes them through *trusted publishing*, with no token to store.

1. On https://pypi.org/manage/account/publishing/, add a *pending publisher*: project `sralign`, owner `Mae-4815162342`, repository `sralign`, workflow `release.yml`, environment `pypi`.
2. In the GitHub repository, create the `pypi` environment (Settings → Environments).
3. Update the version in `Cargo.toml` (the single source of the version), then:

```bash
git tag v0.2.3 && git push origin v0.2.3
```

To try a release on TestPyPI first, run the workflow manually (Actions → Release → Run workflow), with a *pending publisher* configured on test.pypi.org for the `testpypi` environment.

To check the packages locally before publishing:

```bash
pip install maturin twine
maturin sdist -o dist && maturin build --release -o dist && twine check --strict dist/*
```

## Development

```bash
cargo test --release --features cuda   # unit tests + emulated CUDA kernel parity
maturin develop --release && pytest tests/python
```

Layout:

```
src/            Rust core: minimizer.rs, index.rs (minimizer table), align.rs (anchors/chaining/extension/pairing/MAPQ), dp.rs (banded DP),
                source.rs (ENA/HTTP/sra-tools), bam.rs (BAM/BGZF), pipeline.rs, gpu/ (CUDA), python.rs (PyO3)
python/sralign/ Python package and CLI
scripts/        align_local.py, align_remote.py, simulate.py (genome + reads with ground truth), evaluate.py (accuracy)
bench/          benchmark and plots
tests/          Rust tests (GPU emulation), Python tests (end-to-end, CI) and real_data/ (your own data)
```

MIT licence.
