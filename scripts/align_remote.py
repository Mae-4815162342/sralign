#!/usr/bin/env python3
"""Align remote data (SRA/ENA or URLs) with sralign, without storing any FASTQ.

Examples
--------
    # a few runs, one BAM per run (the index is built on first use)
    python align_remote.py -r genome.fa.gz -a SRR390728 SRR1553607 -o bams/ -t 16 --sort

    # an experiment or a project: all its runs, merged into one BAM per accession given
    python align_remote.py -x genome.sri -a PRJNA257197 SRX079566 --group-by query -o bams/

    # a list in a file (NCBI SraRunTable.csv, ENA TSV export, or plain text)
    python align_remote.py -x genome.sri -l accessions.txt -o bams/ --jobs 2 -- --very-sensitive

    # quick test on the first 100,000 pairs of each run (--max-reads counts per run)
    python align_remote.py -x genome.sri -a SRR390728 --max-reads 100000 -o test/

    # see what would be downloaded (runs, layout, size) without running anything
    python align_remote.py -x genome.sri -l accessions.txt --dry-run

Formats accepted by --list (one entry per line, '#' = comment):
  * accessions only:                    SRR390728   /  SRX079566  /  PRJNA257197
  * accession + sample name:            SRR390728  WT_rep1        (tab, comma or spaces)
      -> several runs with the same name are merged into a single BAM "WT_rep1"
  * direct URLs:                        mysample  https://.../x_R1.fq.gz  https://.../x_R2.fq.gz
  * SraRunTable.csv (NCBI) or ENA TSV:  "Run" / "run_accession" column; the
      "Sample Name" / "sample_alias" column (or the one given by --name-column) is the name.

Grouping (--group-by):
  run     one BAM per run (default)
  query   one BAM per accession given (all runs of an SRX/SRS/PRJNA together)
  name    one BAM per sample name (2nd column of the list or --name-column)
In a merged BAM, each run keeps its own @RG (ID = run) and SM = the group name.

Outputs in --outdir: <name>.bam (+ .bai with --sort), <name>.log, <name>.json,
summary.tsv. Existing BAMs are skipped (restart after an interruption), unless --force.
After a network failure, a group is retried up to --retries times.
"""
import argparse
import csv
import io
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import threading
import time
from collections import OrderedDict
from concurrent.futures import ThreadPoolExecutor

ACC_RE = re.compile(r"^(?:[SED]R[RXSP]\d+|SAM[NED][A-Z]?\d+|PRJ[NED][A-Z]\d+|GS[EM]\d+)$", re.I)
RUN_RE = re.compile(r"^[SED]RR\d+$", re.I)
URL_RE = re.compile(r"^(https?|ftp)://", re.I)
_print_lock = threading.Lock()


def log(msg):
    with _print_lock:
        print(f"[align_remote] {msg}", file=sys.stderr, flush=True)


def safe_name(s):
    return re.sub(r"[^A-Za-z0-9._-]+", "_", s).strip("_") or "sample"


# ---------------------------------------------------------------- list parsing

def parse_list(path, name_column):
    """Return entries: dict(kind='acc'|'url', value(s), name)."""
    text = open(path, encoding="utf-8-sig").read()
    lines = [l for l in text.splitlines() if l.strip() and not l.lstrip().startswith("#")]
    if not lines:
        return []
    first = lines[0]
    delim = "\t" if "\t" in first else ("," if "," in first else None)
    if delim:
        header = [h.strip() for h in next(csv.reader([first], delimiter=delim))]
        lower = [h.lower() for h in header]
        run_col = next((i for i, h in enumerate(lower) if h in ("run", "run_accession", "acc", "accession")), None)
        if run_col is not None:
            # NCBI SraRunTable.csv / ENA filereport TSV
            want = [name_column.lower()] if name_column else ["sample name", "sample_name", "sample_alias",
                                                               "sample_title", "library name", "library_name"]
            name_col = next((lower.index(w) for w in want if w in lower), None)
            if name_column and name_col is None:
                sys.exit(f"error: column '{name_column}' not found in {path} (columns: {', '.join(header)})")
            out = []
            for row in csv.reader(io.StringIO("\n".join(lines[1:])), delimiter=delim):
                if len(row) <= run_col or not row[run_col].strip():
                    continue
                name = row[name_col].strip() if name_col is not None and len(row) > name_col else None
                out.append({"kind": "acc", "acc": row[run_col].strip(), "name": name or None})
            return out
    out = []
    for l in lines:
        f = [x for x in re.split(r"[\t,; ]+", l.strip()) if x]
        urls = [x for x in f if URL_RE.match(x)]
        if urls:
            name = next((x for x in f if not URL_RE.match(x)), None)
            if len(urls) > 2:
                sys.exit(f"error: more than two URLs on line: {l}")
            if not name:
                name = re.sub(r"(_R?[12])?\.f(ast)?q(\.gz)?$", "", os.path.basename(urls[0]))
            out.append({"kind": "url", "urls": urls, "name": name})
        else:
            out.append({"kind": "acc", "acc": f[0], "name": f[1] if len(f) > 1 else None})
    return out


# ---------------------------------------------------------------- resolution

def resolve(acc, ena_base):
    cmd = ["sralign", "resolve", acc, "--json"]
    if ena_base:
        cmd += ["--ena-base", ena_base]
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError(p.stderr.strip().splitlines()[-1] if p.stderr.strip() else f"code {p.returncode}")
    return json.loads(p.stdout)


def build_groups(entries, group_by, ena_base, source, have_sratools):
    """Return OrderedDict name -> list of units (dict type, run/urls, layout, bytes, query)."""
    groups = OrderedDict()
    problems = []
    for e in entries:
        if e["kind"] == "url":
            urls = e["urls"]
            unit = {"type": "url", "urls": urls, "layout": "paired" if len(urls) == 2 else "single",
                    "run": safe_name(e["name"]), "bytes": None, "reads": None, "query": e["name"]}
            groups.setdefault(safe_name(e["name"]), []).append(unit)
            continue
        acc = e["acc"]
        if not ACC_RE.match(acc):
            log(f"warning: '{acc}' does not look like an SRA/ENA accession, trying anyway")
        runs = None
        if source != "sra-tools":
            try:
                runs = resolve(acc, ena_base)
            except Exception as ex:  # noqa: BLE001
                if source == "ena" or not (have_sratools and RUN_RE.match(acc)):
                    problems.append(f"{acc}: could not be resolved ({ex})")
                    continue
                log(f"{acc}: ENA unreachable ({ex}), falling back to sra-tools")
        if runs is None:
            runs = [{"run": acc, "layout": "auto", "urls": [], "read_count": None, "bytes": None}]
        for r in runs:
            if group_by == "run":
                key = safe_name(e["name"]) if (e["name"] and len(runs) == 1) else r["run"]
            elif group_by == "query":
                key = safe_name(e["name"] or acc)
            else:  # name
                key = safe_name(e["name"] or r["run"])
            unit = {"type": "sra", "run": r["run"], "layout": r["layout"], "urls": r["urls"],
                    "bytes": r.get("bytes"), "reads": r.get("read_count"), "query": acc}
            if not r["urls"] and source == "ena":
                problems.append(f"{r['run']}: no FASTQ at ENA (try --source auto or sra-tools)")
                continue
            groups.setdefault(key, [])
            if not any(u["run"] == unit["run"] for u in groups[key]):
                groups[key].append(unit)
    return groups, problems


# ---------------------------------------------------------------- alignment

def sralign_supports(*options):
    try:
        h = subprocess.run(["sralign", "align", "--help"], capture_output=True, text=True).stdout
    except OSError:
        return set()
    return {o for o in options if o in h}


SUPPORTED = set()


def group_commands(name, units, args, index, threads, out_target):
    """One sralign command per group (several runs -> --merge, one @RG per run)."""
    base = ["sralign", "align", "-x", index, "-p", str(threads), "--metrics", None, "--merge"]
    if args.max_reads:
        base += ["--max-reads", str(args.max_reads)]
    if "--sample" in SUPPORTED:
        base += ["--sample", name]
    runs = [u for u in units if u["type"] == "sra"]
    urls = [u for u in units if u["type"] == "url"]
    cmds = []
    if runs:
        c = base + ["--sra", *[u["run"] for u in runs], "--source", args.source]
        if args.layout != "auto":
            c += ["--layout", args.layout]
        if args.ena_base:
            c += ["--ena-base", args.ena_base]
        cmds.append(c)
    for u in urls:
        c = list(base)
        if u["layout"] == "paired":
            c += ["-1", u["urls"][0], "-2", u["urls"][1]]
        elif args.interleaved:
            c += ["--interleaved", u["urls"][0]]
        else:
            c += ["-U", u["urls"][0]]
        if "--read-group" in SUPPORTED:
            c += ["--read-group", u["run"]]
        cmds.append(c)
    return [c + ["-o", out_target] + args.extra for c in cmds]


def run_one(cmd, out, sort, args, lf):
    tmp = out + ".tmp"
    if sort:
        i = cmd.index("-o")
        cmd = cmd[:i + 1] + ["-"] + cmd[i + 2:]
        p1 = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=lf)
        st = max(1, args.threads_per_job // 4)
        p2 = subprocess.run(["samtools", "sort", "-@", str(st), "-m", args.sort_mem, "-T", tmp, "-o", tmp, "-"],
                            stdin=p1.stdout, stderr=lf)
        p1.stdout.close()
        rc = p1.wait() or p2.returncode
    else:
        i = cmd.index("-o")
        cmd = cmd[:i + 1] + [tmp] + cmd[i + 2:]
        rc = subprocess.run(cmd, stderr=lf).returncode
    if rc == 0:
        os.replace(tmp, out)
    else:
        for f in os.listdir(os.path.dirname(out) or "."):
            if f.startswith(os.path.basename(tmp)):
                os.remove(os.path.join(os.path.dirname(out) or ".", f))
    return rc


def align_group(name, units, args, index):
    out = os.path.join(args.outdir, f"{name}.bam")
    metrics = os.path.join(args.outdir, f"{name}.json")
    logf = os.path.join(args.outdir, f"{name}.log")
    if os.path.exists(out) and not args.force:
        log(f"{name}: already done, skipped (--force to redo)")
        return summarize(name, units, out, metrics, None, "ok (already done)")
    cmds = group_commands(name, units, args, index, args.threads_per_job, out)
    t0 = time.time()
    with open(os.devnull if args.dry_run else logf, "w") as lf:
        parts = []
        for k, cmd in enumerate(cmds):
            part = out if len(cmds) == 1 else os.path.join(args.outdir, f".{name}.part{k}.bam")
            met = metrics if len(cmds) == 1 else os.path.join(args.outdir, f".{name}.part{k}.json")
            cmd[cmd.index("--metrics") + 1] = met
            pretty = " ".join(shlex.quote(c) for c in cmd)
            if args.sort:
                pretty = pretty.replace(f" -o {shlex.quote(part)}", " -o -") + f" | samtools sort -o {shlex.quote(part)} -"
            log(f"{name}: {pretty}")
            lf.write(pretty + "\n")
            lf.flush()
            if args.dry_run:
                continue
            rc = 1
            for attempt in range(1, args.retries + 2):
                rc = run_one(list(cmd), part, args.sort, args, lf)
                if rc == 0:
                    break
                if attempt <= args.retries:
                    wait = 30 * attempt
                    log(f"{name}: failed (code {rc}), retry {attempt}/{args.retries} in {wait} s")
                    lf.write(f"--- retry {attempt} ---\n")
                    lf.flush()
                    time.sleep(wait)
            if rc != 0:
                log(f"{name}: FAILED (code {rc}), see {logf}")
                return {"name": name, "status": f"failed ({rc})", "runs": ",".join(u["run"] for u in units), "log": logf}
            parts.append((part, met))
        if args.dry_run:
            return None
        if len(parts) > 1:
            mcmd = ["samtools", "merge", "-f", "-@", str(args.threads_per_job)]
            if not args.sort:
                mcmd.append("-n")
            mcmd += [out] + [p for p, _ in parts]
            subprocess.run(mcmd, check=True, stderr=lf)
            reps = []
            for p, m in parts:
                with open(m) as fh:
                    reps.extend(json.load(fh))
                os.remove(p)
                os.remove(m)
            with open(metrics, "w") as fh:
                json.dump(reps, fh, indent=2)
        if args.sort:
            subprocess.run(["samtools", "index", "-@", str(args.threads_per_job), out], check=True, stderr=lf)
    return summarize(name, units, out, metrics, time.time() - t0, "ok")


def summarize(name, units, out, metrics, seconds, status):
    row = OrderedDict(name=name, status=status, queries=",".join(OrderedDict.fromkeys(u["query"] for u in units)),
                      runs=",".join(u["run"] for u in units),
                      layout="+".join(sorted({u["layout"] for u in units})), reads=None, pairs=None,
                      alignment_rate=None, concordant_rate=None, library=None, downloaded_mb=None,
                      seconds=round(seconds, 1) if seconds else None,
                      bam_mb=round(os.path.getsize(out) / 1e6, 1) if os.path.exists(out) else None, bam=out)
    try:
        with open(metrics) as fh:
            reps = json.load(fh)
    except (OSError, ValueError):
        return row
    row["reads"] = sum(r.get("reads", 0) for r in reps) or None
    row["pairs"] = sum(r.get("pairs", 0) for r in reps) or None
    row["downloaded_mb"] = round(sum(r.get("net_bytes", 0) for r in reps) / 1e6, 1)
    rates, conc = [], []
    for r in reps:
        s = r.get("summary", "")
        m = re.search(r"([\d.]+)% overall alignment rate", s)
        if m:
            rates.append(float(m.group(1)))
        m1 = re.search(r"\(([\d.]+)%\) aligned concordantly exactly 1 time", s)
        m2 = re.search(r"\(([\d.]+)%\) aligned concordantly >1 times", s)
        if m1 and m2:
            conc.append(float(m1.group(1)) + float(m2.group(1)))
        if r.get("pair_models") and not row["library"]:
            row["library"] = r["pair_models"][0].split(": ", 1)[-1].split(", concordant")[0]
    if rates:
        row["alignment_rate"] = round(sum(rates) / len(rates), 2)
    if conc:
        row["concordant_rate"] = round(sum(conc) / len(conc), 2)
    if seconds is None:
        row["seconds"] = round(sum(r.get("seconds", 0) for r in reps), 1) or None
    return row


def human(n):
    if not n:
        return "?"
    for u in ("B", "KB", "MB", "GB", "TB"):
        if n < 1024:
            return f"{n:.0f} {u}"
        n /= 1024
    return f"{n:.1f} PB"


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ref = ap.add_mutually_exclusive_group(required=True)
    ref.add_argument("-r", "--reference", help="genome FASTA (path, .gz accepted); the index is built if needed")
    ref.add_argument("-x", "--index", help="prebuilt sralign index (.sri)")
    src = ap.add_argument_group("data (at least one of the two)")
    src.add_argument("-a", "--accessions", nargs="+", default=[], metavar="ACC",
                     help="SRA/ENA accessions (SRR, SRX, SRS, SRP, PRJNA, SAMN...) or FASTQ URLs")
    src.add_argument("-l", "--list", help="file listing accessions / URLs (see formats above)")
    ap.add_argument("--name-column", default=None, help="column of the --list file to use as sample name")
    ap.add_argument("--group-by", choices=["run", "query", "name"], default=None,
                    help="one BAM per run (default), per accession given, or per sample name "
                         "(default: 'name' when the list contains names)")
    ap.add_argument("-o", "--outdir", default="sralign_out")
    ap.add_argument("-t", "--threads", type=int, default=os.cpu_count() or 4, help="total threads")
    ap.add_argument("-j", "--jobs", type=int, default=1, help="groups aligned in parallel (threads are shared)")
    ap.add_argument("--source", choices=["auto", "ena", "sra-tools"], default="auto",
                    help="auto: ENA over HTTPS, sra-tools as fallback (default)")
    ap.add_argument("--layout", choices=["auto", "single", "paired"], default="auto")
    ap.add_argument("--interleaved", action="store_true", help="single URLs contain interleaved pairs")
    ap.add_argument("--max-reads", type=int, default=0, help="limit to N reads/pairs per run (quick test)")
    ap.add_argument("--sort", action="store_true", help="coordinate-sort and index (samtools required)")
    ap.add_argument("--sort-mem", default="768M")
    ap.add_argument("--retries", type=int, default=2, help="retries per group after a failure (default 2)")
    ap.add_argument("--index-dir", default=None, help="where to write the built index (default: next to the genome)")
    ap.add_argument("--force", action="store_true", help="redo existing BAMs")
    ap.add_argument("--dry-run", action="store_true", help="resolve and print the plan without aligning anything")
    ap.add_argument("--ena-base", default=None, help=argparse.SUPPRESS)
    ap.add_argument("extra", nargs=argparse.REMAINDER, help="after '--': options passed to 'sralign align'")
    args = ap.parse_args()
    args.extra = [a for a in args.extra if a != "--"]

    if not shutil.which("sralign"):
        sys.exit("error: the 'sralign' command was not found (pip install sralign, or pip install . in the repository)")
    if args.sort and not shutil.which("samtools"):
        sys.exit("error: --sort requires samtools in the PATH")
    SUPPORTED.update(sralign_supports("--read-group", "--sample", "--max-reads", "--metrics"))
    if "--metrics" not in SUPPORTED:
        sys.exit(f"error: the sralign command found ({shutil.which('sralign')}) does not respond correctly")
    missing = {"--read-group", "--sample", "--max-reads"} - SUPPORTED
    if missing:
        log(f"warning: the installed sralign ({shutil.which('sralign')}) is too old ({' '.join(sorted(missing))} "
            "unknown); reinstall it from the latest version of the repository (python3 -m pip install -e .)")
        if args.max_reads and "--max-reads" in missing:
            sys.exit("error: --max-reads requires a more recent version of sralign")

    entries = []
    for a in args.accessions:
        entries.append({"kind": "url", "urls": [a], "name": None} if URL_RE.match(a) else {"kind": "acc", "acc": a, "name": None})
    for e in entries:
        if e["kind"] == "url":
            e["name"] = re.sub(r"(_R?[12])?\.f(ast)?q(\.gz)?$", "", os.path.basename(e["urls"][0]))
    if args.list:
        entries += parse_list(args.list, args.name_column)
    if not entries:
        sys.exit("error: nothing to align (use -a and/or -l)")
    group_by = args.group_by or ("name" if any(e.get("name") and e["kind"] == "acc" for e in entries) else "run")

    have_sratools = shutil.which("fastq-dump") is not None
    if args.source == "sra-tools" and not have_sratools:
        sys.exit("error: --source sra-tools requires fastq-dump (sra-tools) in the PATH")
    log(f"resolving {len(entries)} entry(ies)...")
    groups, problems = build_groups(entries, group_by, args.ena_base, args.source, have_sratools)
    for p in problems:
        log(f"PROBLEM: {p}")
    if not groups:
        sys.exit("error: no data to align")
    total = 0
    log(f"{len(groups)} BAM(s) to produce (grouping: {group_by}):")
    for name, units in groups.items():
        size = sum(u["bytes"] or 0 for u in units)
        total += size
        desc = ", ".join(f"{u['run']} ({u['layout']}, {human(u['bytes'])})" for u in units)
        log(f"  {name}: {desc}")
    log(f"total volume to stream: {human(total)}" + (" (before --max-reads)" if args.max_reads else "")
        + "; nothing but the BAMs is written to disk")

    # index
    if args.index:
        index = args.index
        if not os.path.exists(index):
            sys.exit(f"error: index {index} not found")
    else:
        if not os.path.exists(args.reference):
            sys.exit(f"error: genome {args.reference} not found")
        stem = re.sub(r"\.(fa|fasta|fna)(\.gz)?$", "", os.path.basename(args.reference))
        index = os.path.join(args.index_dir or os.path.dirname(os.path.abspath(args.reference)), stem + ".sri")
        if os.path.exists(index) and os.path.getmtime(index) >= os.path.getmtime(args.reference):
            log(f"reusing existing index: {index}")
        else:
            log(f"building index {index}")
            if not args.dry_run:
                subprocess.run(["sralign", "index", args.reference, "-o", index], check=True)

    if not args.dry_run:
        os.makedirs(args.outdir, exist_ok=True)
    args.jobs = max(1, min(args.jobs, len(groups)))
    args.threads_per_job = max(1, args.threads // args.jobs)
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        rows = list(pool.map(lambda kv: align_group(kv[0], kv[1], args, index), groups.items()))
    if args.dry_run:
        return 0
    rows = [r for r in rows if r]
    summary = os.path.join(args.outdir, "summary.tsv")
    cols = list(OrderedDict.fromkeys(k for r in rows for k in r))
    with open(summary, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join("" if r.get(c) is None else str(r.get(c)) for c in cols) + "\n")
    log(f"summary: {summary}")
    w = max(len(r["name"]) for r in rows)
    for r in rows:
        info = f"aligned {r['alignment_rate']}%" if r.get("alignment_rate") is not None else ""
        if r.get("concordant_rate") is not None:
            info += f", concordant {r['concordant_rate']}%"
        if r.get("downloaded_mb") is not None:
            info += f", {r['downloaded_mb']} MB downloaded"
        log(f"  {r['name']:<{w}}  {r['status']:<16} {info}")
    for p in problems:
        log(f"PROBLEM: {p}")
    return 1 if problems or any(not str(r["status"]).startswith("ok") for r in rows) else 0


if __name__ == "__main__":
    sys.exit(main())
