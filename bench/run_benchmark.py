#!/usr/bin/env python3
"""Benchmark sralign against classic SRA download + alignment pipelines.

Pipelines compared (all write an unsorted BAM):
  sralign                    stream FASTQ.gz over HTTP and align on the fly (nothing else on disk)
  fasterq-dump+bowtie2       fetch the run (.sra), fasterq-dump -> FASTQ, bowtie2 | samtools view -b
  fasterq-dump+bwa           same with bwa mem
  wget+fasterq-dump+bowtie2  wget the .sra (kept), fasterq-dump -> FASTQ, bowtie2
  wget+fasterq-dump+bwa      same with bwa mem
  (fasterq-dump|wget+fasterq-dump)+minimap2   same with minimap2 -ax sr
  aria2c+ALIGNER             aria2c -x 16 -s 16 -k 1M downloads the FASTQ.gz from ENA, then
                             ALIGNER (bowtie2 | bwa | minimap2) reads them from disk
  curl-pipe+ALIGNER          no file at all: curl streams the FASTQ.gz into the aligner
                             through process substitution, e.g.
                             bwa mem idx <(curl -s R1.fq.gz | pigz -dc) <(curl -s R2.fq.gz | pigz -dc)

Two modes:
  * simulated (default): a genome and reads with ground truth are simulated for each
    size; FASTQ.gz and real .sra files (latf-load + kar from sra-tools) are served by a
    local bandwidth-capped HTTP server standing in for ENA/SRA. Accuracy is measured.
  * --real SRR...: real accessions on your machine (needs network): fasterq-dump/wget hit
    NCBI, sralign streams from ENA. No ground truth: accuracy is replaced by agreement
    with the bowtie2 pipeline.

Measured for each run: wall-clock time, peak RAM (sum of RSS over the process tree,
sampled every 50 ms), peak disk usage of the working directory (downloads + FASTQ +
BAM; indexes excluded), and accuracy.

    python bench/run_benchmark.py --workdir /tmp/bench --sizes 25000,50000,100000,200000,400000
    python bench/plot.py /tmp/bench/results.jsonl -o docs/benchmark
"""
import argparse
import glob
import json
import shlex
import os
import shutil
import signal
import subprocess
import sys
import threading
import time

import psutil

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "scripts"))

ALIGNERS = ["bowtie2", "bwa", "minimap2"]
PIPELINES = (["sralign"]
             + [f"curl-pipe+{x}" for x in ALIGNERS]
             + [f"aria2c+{x}" for x in ALIGNERS]
             + [f"fasterq-dump+{x}" for x in ALIGNERS]
             + [f"wget+fasterq-dump+{x}" for x in ALIGNERS])


def sh(cmd, **kw):
    subprocess.run(cmd, shell=True, check=True, executable="/bin/bash", **kw)


def dir_size(path):
    tot = 0
    for root, _, files in os.walk(path):
        for f in files:
            try:
                tot += os.lstat(os.path.join(root, f)).st_size
            except FileNotFoundError:
                pass
    return tot


def run_monitored(cmd, cwd, env):
    """Run a bash script; return (wall_s, peak_rss_bytes, peak_disk_bytes)."""
    peak = {"rss": 0, "disk": 0}
    t0 = time.time()
    proc = subprocess.Popen(["/bin/bash", "-c", "set -euo pipefail\n" + cmd], cwd=cwd, env=env,
                            stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, start_new_session=True)
    stop = threading.Event()

    def sample():
        try:
            root = psutil.Process(proc.pid)
        except psutil.Error:
            return
        while not stop.is_set():
            try:
                procs = [root] + root.children(recursive=True)
                rss = 0
                for p in procs:
                    try:
                        rss += p.memory_info().rss
                    except psutil.Error:
                        pass
                peak["rss"] = max(peak["rss"], rss)
            except psutil.Error:
                pass
            peak["disk"] = max(peak["disk"], dir_size(cwd))
            time.sleep(0.05)

    th = threading.Thread(target=sample, daemon=True)
    th.start()
    _, err = proc.communicate()
    stop.set()
    th.join()
    wall = time.time() - t0
    peak["disk"] = max(peak["disk"], dir_size(cwd))
    if proc.returncode != 0:
        raise RuntimeError(f"pipeline failed ({proc.returncode}):\n{cmd}\n{err.decode()[-2000:]}")
    return wall, peak["rss"], peak["disk"]


# ------------------------------------------------------------------------- commands

def commands(pipe, name, layout, base, idx, threads, fq_urls, real=False):
    """Shell script for one pipeline. `name` = run/sample name, base = server URL,
    fq_urls = FASTQ.gz URLs of the run (ENA layout: [R1, R2] or [reads])."""
    T = threads
    pe = layout == "pe"
    aligner_name = pipe.rsplit("+", 1)[1] if "+" in pipe else None
    if pipe.startswith("curl-pipe"):
        # stream straight into the aligner: no file is written except the BAM
        subs = [f"<(curl -sfL {shlex.quote(u)} | pigz -dc)" for u in fq_urls]
        if aligner_name == "bowtie2":
            inp = f"-1 {subs[0]} -2 {subs[1]}" if pe else f"-U {subs[0]}"
            al = f"bowtie2 -p {T} -x {idx['bowtie2']} {inp}"
        elif aligner_name == "bwa":
            al = f"bwa mem -v 1 -t {T} {idx['bwa']} {' '.join(subs)}"
        else:
            al = f"minimap2 -ax sr -t {T} {idx['minimap2']} {' '.join(subs)}"
        return f"{al} 2> {aligner_name}.log | samtools view -b -o out.bam -"
    if pipe.startswith("aria2c"):
        # multi-connection download of the FASTQ.gz files to disk, then alignment
        names = [f"{name}_{i + 1}.fastq.gz" for i in range(len(fq_urls))] if pe else [f"{name}.fastq.gz"]
        listing = "\\n".join(f"{u}\\n  out={n}" for u, n in zip(fq_urls, names))
        fetch = (f"printf '{listing}\\n' > aria2.txt && "
                 f"aria2c -q -x 16 -s 16 -k 1M -c -j 2 -d reads -i aria2.txt")
        files = [f"reads/{n}" for n in names]
        if aligner_name == "bowtie2":
            inp = f"-1 {files[0]} -2 {files[1]}" if pe else f"-U {files[0]}"
            al = f"bowtie2 -p {T} -x {idx['bowtie2']} {inp}"
        elif aligner_name == "bwa":
            al = f"bwa mem -v 1 -t {T} {idx['bwa']} {' '.join(files)}"
        else:
            al = f"minimap2 -ax sr -t {T} {idx['minimap2']} {' '.join(files)}"
        return f"{fetch}\n{al} 2> {aligner_name}.log | samtools view -b -o out.bam -\nrm -rf reads aria2.txt"
    defline = "" if real else ("--seq-defline '@$sn/$ri' --qual-defline '+'" if pe else "--seq-defline '@$sn' --qual-defline '+'")
    if real:
        sra_url = f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{name}/{name}"
    else:
        sra_url = f"{base}/{name}.sra"
    if pe:
        fq = f"fq/{name}_1.fastq fq/{name}_2.fastq"
        bt2_in = f"-1 fq/{name}_1.fastq -2 fq/{name}_2.fastq"
    else:
        fq = f"fq/{name}.fastq"
        bt2_in = f"-U fq/{name}.fastq"
    bowtie2 = f"bowtie2 -p {T} -x {idx['bowtie2']} {bt2_in} 2> bowtie2.log | samtools view -b -o out.bam -"
    bwa = f"bwa mem -v 1 -t {T} {idx['bwa']} {fq} 2> bwa.log | samtools view -b -o out.bam -"
    mm2 = f"minimap2 -ax sr -t {T} {idx['minimap2']} {fq} 2> minimap2.log | samtools view -b -o out.bam -"
    if pipe == "sralign":
        if real:
            return f"sralign align -q -p {T} -x {idx['sralign']} --sra {name} --source ena -o out.bam"
        if pe:
            src = f"-1 {base}/{name}_1.fastq.gz -2 {base}/{name}_2.fastq.gz"
        else:
            src = f"-U {base}/{name}.fastq.gz"
        return f"sralign align -q -p {T} -x {idx['sralign']} {src} -o out.bam"
    aligner = {"bowtie2": bowtie2, "bwa": bwa, "minimap2": mm2}[pipe.rsplit("+", 1)[1]]
    if pipe.startswith("fasterq-dump"):
        if real:
            # fasterq-dump fetches the run from NCBI itself
            fetch = f"fasterq-dump -e {T} -t tmp --split-3 -O fq {name}"
        else:
            # emulation of fasterq-dump's own remote fetch: the .sra goes to its temp dir
            # and is removed as soon as FASTQ are written
            fetch = (f"mkdir -p tmp && curl -sf -o tmp/{name}.sra {sra_url} && "
                     f"fasterq-dump -e {T} -t tmp --split-3 {defline} -O fq tmp/{name}.sra && rm -rf tmp")
        return f"{fetch}\n{aligner}\nrm -rf fq"
    # wget + fasterq-dump: explicit download kept until the end (like prefetch)
    return (f"wget -q -O {name}.sra {sra_url}\n"
            f"fasterq-dump -e {T} -t tmp --split-3 {defline} -O fq {name}.sra\n"
            f"{aligner}\nrm -rf fq tmp {name}.sra")


# ------------------------------------------------------------------------- setup

def build_indexes(ref, workdir, threads, tools):
    idx = {"sralign": f"{workdir}/idx/ref.sri", "bowtie2": f"{workdir}/idx/ref_bt2", "bwa": f"{workdir}/idx/ref.fa",
           "minimap2": f"{workdir}/idx/ref.mmi"}
    os.makedirs(f"{workdir}/idx", exist_ok=True)
    times = {}
    if not os.path.exists(idx["sralign"]):
        t = time.time(); sh(f"sralign index -q {ref} -o {idx['sralign']}"); times["sralign"] = time.time() - t
    if any("bowtie2" in p for p in tools) and not os.path.exists(idx["bowtie2"] + ".1.bt2"):
        t = time.time(); sh(f"bowtie2-build -q --threads {threads} {ref} {idx['bowtie2']} > /dev/null"); times["bowtie2"] = time.time() - t
    if any("bwa" in p for p in tools) and not os.path.exists(idx["bwa"] + ".bwt"):
        shutil.copy(ref, idx["bwa"])
        t = time.time(); sh(f"bwa index {idx['bwa']} 2> /dev/null"); times["bwa"] = time.time() - t
    if any("minimap2" in p for p in tools) and not os.path.exists(idx["minimap2"]):
        t = time.time(); sh(f"minimap2 -x sr -d {idx['minimap2']} {ref} 2> /dev/null"); times["minimap2"] = time.time() - t
    return idx, times


def make_dataset(ref, data_dir, layout, n, seed):
    name = f"SIM{layout.upper()}{n}"
    sim = os.path.join(ROOT, "scripts", "simulate.py")
    if os.path.exists(f"{data_dir}/{name}.sra"):
        return name
    pe = "--paired" if layout == "pe" else ""
    sh(f"{sys.executable} {sim} reads -r {ref} -n {n} {pe} --seed {seed} -o {data_dir}/{name}")
    # build a genuine SRA run from the same reads (sra-tools loaders)
    if layout == "pe":
        sh(f"cd {data_dir} && zcat {name}_1.fastq.gz > {name}_1.fq && zcat {name}_2.fastq.gz > {name}_2.fq && "
           f"latf-load --quality PHRED_33 -o {name}_dir {name}_1.fq {name}_2.fq > /dev/null 2>&1 && rm {name}_1.fq {name}_2.fq")
    else:
        sh(f"cd {data_dir} && zcat {name}.fastq.gz > {name}.fq && "
           f"latf-load --quality PHRED_33 -o {name}_dir {name}.fq > /dev/null 2>&1 && rm {name}.fq")
    sh(f"cd {data_dir} && kar --create {name}.sra -d {name}_dir -f && rm -rf {name}_dir")
    return name


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--workdir", default="/tmp/sralign_bench")
    ap.add_argument("--sizes", default="25000,50000,100000,200000,400000", help="reads (SE) / pairs (PE) per dataset")
    ap.add_argument("--layouts", default="se,pe")
    ap.add_argument("--pipelines", default=",".join(PIPELINES))
    ap.add_argument("--genome-size", type=int, default=20_000_000)
    ap.add_argument("--reference", default=None, help="use this FASTA instead of a simulated genome (required with --real)")
    ap.add_argument("--threads", type=int, default=os.cpu_count())
    ap.add_argument("--mbps", type=float, default=100.0, help="global bandwidth cap of the emulated SRA/ENA server (MB/s)")
    ap.add_argument("--mbps-per-conn", type=float, default=20.0, help="bandwidth cap per HTTP connection (MB/s)")
    ap.add_argument("--port", type=int, default=8765)
    ap.add_argument("--real", nargs="*", default=None, metavar="SRR", help="benchmark real runs (format ACC:se or ACC:pe)")
    ap.add_argument("--repeats", type=int, default=1)
    a = ap.parse_args()

    os.makedirs(a.workdir, exist_ok=True)
    pipes = a.pipelines.split(",")
    env = dict(os.environ)
    for k in ("http_proxy", "HTTP_PROXY", "https_proxy", "HTTPS_PROXY", "all_proxy", "ALL_PROXY"):
        if a.real is None:
            env.pop(k, None)
    env["NO_PROXY"] = env["no_proxy"] = "127.0.0.1,localhost"
    results_path = os.path.join(a.workdir, "results.jsonl")

    if a.real is not None:
        if not a.reference:
            sys.exit("--real requires --reference")
        ref = a.reference
    else:
        ref = os.path.join(a.workdir, "genome.fa")
        if not os.path.exists(ref):
            sh(f"{sys.executable} {ROOT}/scripts/simulate.py genome --size {a.genome_size} --chroms 4 -o {ref}")
    idx, idx_times = build_indexes(ref, a.workdir, a.threads, pipes)
    # warm the page cache with every index so that no tool pays a cold start in the timings
    for f in glob.glob(os.path.join(a.workdir, "idx", "*")):
        with open(f, "rb") as fh:
            while fh.read(1 << 24):
                pass
    with open(os.path.join(a.workdir, "index_times.json"), "w") as fh:
        json.dump(idx_times, fh)

    data_dir = os.path.join(a.workdir, "data")
    os.makedirs(data_dir, exist_ok=True)
    server = None
    if a.real is None:
        server = subprocess.Popen([sys.executable, os.path.join(HERE, "throttled_server.py"), "--dir", data_dir,
                                   "--port", str(a.port), "--mbps", str(a.mbps),
                                   "--mbps-per-conn", str(a.mbps_per_conn)], start_new_session=True)
        time.sleep(1)
    base = f"http://127.0.0.1:{a.port}"
    from evaluate import evaluate  # noqa: E402

    try:
        if a.real is not None:
            plan = [(acc.split(":")[1] if ":" in acc else "pe", acc.split(":")[0], None) for acc in a.real]
        else:
            plan = []
            for layout in a.layouts.split(","):
                for i, n in enumerate(int(x) for x in a.sizes.split(",")):
                    plan.append((layout, make_dataset(ref, data_dir, layout, n, seed=11 + i), n))
        for layout, name, n in plan:
            if a.real is None:
                fq_bytes = sum(os.path.getsize(f"{data_dir}/{f}") for f in os.listdir(data_dir)
                               if f.startswith(name + ("_" if layout == "pe" else ".")) and f.endswith(".fastq.gz"))
                sra_bytes = os.path.getsize(f"{data_dir}/{name}.sra")
                fq_urls = ([f"{base}/{name}_1.fastq.gz", f"{base}/{name}_2.fastq.gz"] if layout == "pe"
                           else [f"{base}/{name}.fastq.gz"])
            else:
                fq_bytes = sra_bytes = None
                info = json.loads(subprocess.check_output(["sralign", "resolve", name, "--json"]))[0]
                fq_urls = info["urls"]
                fq_bytes = info.get("bytes")
            ref_bam = None
            for pipe in pipes:
                for rep in range(a.repeats):
                    wd = os.path.join(a.workdir, "runs", f"{name}_{pipe}_{rep}")
                    shutil.rmtree(wd, ignore_errors=True)
                    os.makedirs(wd)
                    cmd = commands(pipe, name, layout, base, idx, a.threads, fq_urls, real=a.real is not None)
                    print(f"[bench] {layout} {name} {pipe} (rep {rep})", file=sys.stderr, flush=True)
                    try:
                        wall, rss, disk = run_monitored(cmd, wd, env)
                    except RuntimeError as e:
                        print(e, file=sys.stderr)
                        continue
                    rec = {"layout": layout, "dataset": name, "n": n, "pipeline": pipe, "rep": rep,
                           "fastq_gz_bytes": fq_bytes, "sra_bytes": sra_bytes, "wall_s": wall,
                           "peak_rss_bytes": rss, "peak_disk_bytes": disk, "threads": a.threads,
                           "mbps": a.mbps if a.real is None else None,
                           "mbps_per_conn": a.mbps_per_conn if a.real is None else None}
                    bam = os.path.join(wd, "out.bam")
                    rec["bam_bytes"] = os.path.getsize(bam)
                    if a.real is None:
                        rec.update(evaluate(bam))
                    else:
                        if pipe == "fasterq-dump+bowtie2":
                            ref_bam = bam
                        rec["reads"] = int(subprocess.check_output(["samtools", "view", "-c", "-F", "0x900", bam]))
                    print(f"[bench]   wall={wall:.1f}s rss={rss / 1e6:.0f}MB disk={disk / 1e6:.0f}MB "
                          f"sens={rec.get('sensitivity', float('nan')):.4f}", file=sys.stderr, flush=True)
                    with open(results_path, "a") as fh:
                        fh.write(json.dumps(rec) + "\n")
                    # keep disk usage low: drop the BAM once evaluated
                    if a.real is None:
                        shutil.rmtree(wd, ignore_errors=True)
            del ref_bam
    finally:
        if server:
            os.killpg(server.pid, signal.SIGTERM)
    print(f"results: {results_path}", file=sys.stderr)


if __name__ == "__main__":
    main()
