# sralign algorithm (v0.2)

## Why minimap2

v0.1 followed bowtie2: FM-index and exact seeds. To pick the fastest algorithm, the three reference aligners were timed on the same data: 400,000 reads of 100 bp, simulated 20 Mb genome, 2 threads, alignment only (no download).

| aligner | single-end | paired-end | accuracy SE / PE |
|---|---:|---:|---:|
| bowtie2 2.5.5 | 11.2 s | 38.7 s | 97.26% / 97.90% |
| bwa mem 0.7.19 | 10.5 s | 19.9 s | 97.25% / 97.90% |
| **minimap2 2.31 `-ax sr`** | **3.2 s** | **7.1 s** | 97.23% / 97.88% |
| sralign 0.1 (bowtie2-style FM-index) | 8.1 s | 16.4 s | 97.26% / 97.89% |
| **sralign 0.2 (minimap2-style)** | **3.7 s** | **7.6 s** | 97.27% / 97.89% |

minimap2 is 3 times faster than bwa and bowtie2 at equal accuracy. Most of the gap comes from *seeding*. With an FM-index, a seed costs a backward search (one random memory access per base), then an LF walk to recover each position. With minimap2's minimizers, a seed costs a single hash-table lookup, and positions are stored directly. v0.2 therefore adopts minimap2's *seed-chain-extend* design. It keeps bowtie2-style scoring and MAPQ, whose precision is excellent, and the banded DP extension, which can run on the GPU.

## 1. Index (`src/minimizer.rs`, `src/index.rs`)

- **(w,k) minimizers** (Roberts 2004; Li 2016). Each k-mer is taken in canonical form: the smaller of the two 2-bit encodings, forward strand or reverse complement. Palindromic k-mers are skipped. The canonical form is hashed with minimap2's invertible function (`hash64`). In every window of `w` consecutive k-mers, the one with the smallest hash is kept, computed in O(n) with a monotone deque. N bases break k-mers. Defaults are `k = 21` and `w = 11`, as in `minimap2 -x sr`: roughly one minimizer every 6 bases.
- **Table.** Every reference minimizer is recorded with the value `global_position << 1 | strand`, then all are sorted by hash (parallel sort). The top `b` bits of the hash select a bucket; the remaining bits are stored as a 32-bit key, sorted within the bucket (8 to 16 keys on average). A minimizer occurring once stores its position directly in the value; otherwise the value points to a run of positions. A lookup costs one access to the bucket directory, a small binary search and one value read.
- **Reference** at 4 bits per base, in chromosome coordinates (N preserved), for the extension step. It is uploaded to the GPU as is.
- Single file of 8-byte aligned sections, loaded with `mmap`. Building is very fast: 0.6 s for 20 Mb.
- For the human genome, by estimation: about 520 million minimizers, an index of ~7 GB (comparable to minimap2's) and ~15 GB of RAM during the build.

## 2. Anchors and chaining (`seed_candidates` in `src/align.rs`)

1. **Read minimizers.** They are computed on the read (forward strand) and looked up in the table, with a two-stage software prefetch. Each match gives an **anchor**: relative strand, reference position `x`, position `y` in the read oriented on that strand. Over-represented minimizers (`--max-occ`, 1000 with `--sensitive`, like minimap2's `-f 1000`) are skipped. If a read has *only* over-represented minimizers, the two rarest are sampled (*repeat rescue*, like the second threshold of `-f 1000,5000`).
2. **minimap2 chaining DP.** Anchors are sorted by (strand, x). For each anchor, at most `h = 50` predecessors are examined, within 2000 bp and 100 bp of diagonal drift:

   `f(i) = max( k , f(j) + min(dx, dy, k) − γ(|dx − dy|) )`, with `γ(d) = 0.01·k·d + 0.5·log2(d)`.

   Gap costs are precomputed.
3. **Candidates.** Chains are backtracked by decreasing score, without reusing an anchor. Every chain scoring at least `--chain-ratio` × the best score (0.3 with `--sensitive`) becomes a candidate (strand, chromosome, median diagonal). Candidates on the same diagonal, within the band width, are merged.

## 3. Extension (`src/dp.rs`, `src/gpu/kernels.cu`)

- **Ungapped fast path.** The read is first aligned on the chain diagonal without gaps. In end-to-end mode, if the total penalty is below the cheapest gap (5 + 3 = 8), no gapped alignment can do better and the DP is skipped. In local mode, the fast path is only accepted for a perfect match. In practice, more than 80% of reads take it.
- **Otherwise, banded Gotoh DP**, with bowtie2's scoring:
  - match 0 in end-to-end mode, +2 in local mode;
  - mismatch `2 + ⌊4·min(Q,40)/40⌋`;
  - N −1;
  - gaps −(5 + 3·L);
  - `--score-min L,-0.6,-0.6` in end-to-end mode, `G,20,8` in local mode;
  - `--gbar 4`.

  The inner loop uses a per-row substitution profile and is branch-free in score-only mode.
- **Stopping.** Extension stops after `-D` consecutive extensions that improve neither the best nor the second-best score.
- **GPU.** All candidates of a batch that did not pass the fast path are sent to the `banded_dp_score` kernel, one thread per extension. The reference stays resident on the GPU. Bit-for-bit parity with the CPU is tested by host emulation (`tests/gpu_parity.rs`).

## 4. MAPQ, paired-end, output

- **MAPQ.** bowtie2's V2 model (best versus second-best score, normalised by `perfect − minsc`).
- **Library model.** Unless `-I`, `-X` or `--fr/--rf/--ff` are given, mate orientation (FR, RF or FF) and fragment length are estimated on the first batch, as in bwa mem. The estimate uses pairs whose two mates each have a single hit, on the same chromosome. The majority orientation is kept. The concordant range is 0 to `Q3 + 3·IQR` bp, never below 500 bp (bowtie2's default). The model is printed in the log, then kept for the rest of the run.
- **Paired-end.** The 8 best hits of each mate are kept and concordant pairs are searched (`--fr/--rf/--ff`, `-I/-X`, no *dovetailing*). Without a concordant pair, the missing mate is aligned by DP within the fragment window (*mate rescue*). The pair MAPQ is capped by the best unpaired MAPQ of the two mates. Discordant pairs and unpaired mates are reported as in bowtie2 (`YT:Z:CP/DP/UP`).
- **Output.** Tags `AS XS NM MD YS YT RG`, BAM with parallel BGZF compression, or SAM.

## 5. Streaming (`src/source.rs`, `src/pipeline.rs`)

The ENA portal resolves any accession into runs, layout, FASTQ.gz URLs and their MD5s. Each file is read over HTTPS (or through `fastq-dump --stdout`).

**Verified resume (v0.2.1).** Servers sometimes drop the connection during a long transfer, and some resume at the wrong offset while announcing the right one: the bytes received after the resume are then not the continuation of the file. To make this impossible to miss, at each resume sralign:
- asks again for the last 256 KiB already received (`Range: bytes=pos−256K-`) and checks that the server returns exactly the same bytes. If they differ, it re-downloads the file from the start, skips what was already delivered, and checks the overlap again;
- checks the `Content-Range` announced by the server, the total size and the ETag (sent back as `If-Range`, so a file changed on the server is never spliced);
- asks for the raw bytes (`Accept-Encoding: identity`).

At the end of each file, the size is checked, along with the MD5 published by ENA. Any inconsistency stops the run with an explicit error. Corrupted data is never aligned in silence. Each resume is logged with a `[stream]` prefix, together with the result of the overlap check. For paired-end data, R1 and R2 are parsed by two threads and assembled in the same order, batch by batch, with read-name checks. The three stages (reading, alignment, writing) are connected by bounded channels: RAM stays constant and no FASTQ is ever written to disk.
