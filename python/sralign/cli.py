"""Command-line interface for sralign.

    sralign index  genome.fa.gz -o genome.sri
    sralign resolve SRX123456
    sralign align  -x genome.sri --sra SRR390728 -o SRR390728.bam
    sralign align  -x genome.sri -1 R1.fq.gz -2 R2.fq.gz -o out.bam
    sralign gpu-info -x genome.sri
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shlex
import shutil
import sys
import time

from . import _sralign as core

RUN_RE = re.compile(r"^[SED]RR\d+$", re.I)


def _pair(s: str):
    try:
        a, b = s.split(",")
        return int(a), int(b)
    except ValueError:
        raise argparse.ArgumentTypeError(f"expected two comma-separated integers, got '{s}'")


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="sralign",
        description="Stream reads from SRA/ENA and align them on the fly (minimap2-style aligner, Rust + CUDA).",
    )
    p.add_argument("--version", action="version", version=f"sralign {core.__version__}")
    sub = p.add_subparsers(dest="cmd", required=True)

    # ---------------------------------------------------------------- index
    pi = sub.add_parser("index", help="build a minimizer index from a FASTA file (plain or .gz)")
    pi.add_argument("fasta")
    pi.add_argument("-o", "--output", required=True, help="index file to write (e.g. genome.sri)")
    pi.add_argument("-k", type=int, default=21, help="minimizer k-mer size (10-28, default 21 as minimap2 -x sr)")
    pi.add_argument("-w", type=int, default=11, help="minimizer window size (default 11 as minimap2 -x sr)")
    pi.add_argument("-q", "--quiet", action="store_true")

    # ---------------------------------------------------------------- resolve
    pr = sub.add_parser("resolve", help="list runs, layout and FASTQ URLs of SRA/ENA accessions")
    pr.add_argument("accessions", nargs="+")
    pr.add_argument("--json", action="store_true")
    pr.add_argument("--ena-base", default=None, help=argparse.SUPPRESS)

    # ---------------------------------------------------------------- gpu-info
    pg = sub.add_parser("gpu-info", help="check whether CUDA acceleration is available")
    pg.add_argument("-x", "--index", required=True)
    pg.add_argument("--device", type=int, default=0)

    # ---------------------------------------------------------------- align
    pa = sub.add_parser("align", help="stream + align reads", formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    pa.add_argument("-x", "--index", required=True, help="index built with 'sralign index'")
    src = pa.add_argument_group("input (choose one)")
    src.add_argument("--sra", nargs="+", metavar="ACC", help="SRA/ENA accessions: runs (SRR/ERR/DRR), experiments (SRX), samples, studies (SRP/PRJNA)")
    src.add_argument("-1", dest="r1", nargs="+", help="mate-1 FASTQ files or URLs (gz ok)")
    src.add_argument("-2", dest="r2", nargs="+", help="mate-2 FASTQ files or URLs")
    src.add_argument("-U", dest="unpaired", nargs="+", help="unpaired FASTQ files or URLs ('-' = stdin)")
    src.add_argument("--interleaved", nargs="+", help="interleaved paired FASTQ files or URLs")
    sra = pa.add_argument_group("SRA streaming")
    sra.add_argument("--source", choices=["auto", "ena", "sra-tools"], default="auto",
                     help="ena: stream FASTQ.gz over HTTPS from ENA (no extra software); "
                          "sra-tools: pipe 'fastq-dump --stdout' from NCBI; auto: ENA, falling back to sra-tools")
    sra.add_argument("--layout", choices=["auto", "single", "paired"], default="auto")
    sra.add_argument("--sra-tool", default="fastq-dump", help="sra-tools binary for --source sra-tools")
    sra.add_argument("--sra-tool-args", default="", help="extra arguments passed to the sra-tools binary (quoted string)")
    sra.add_argument("--ena-base", default=None, help=argparse.SUPPRESS)
    out = pa.add_argument_group("output")
    out.add_argument("-o", "--output", default=None, help="output file (.bam/.sam, '-' = SAM on stdout)")
    out.add_argument("--outdir", default=".", help="directory for one BAM per run when several runs are aligned")
    out.add_argument("--merge", action="store_true", help="merge all runs in a single output (one @RG per run)")
    out.add_argument("--read-group", nargs="+", metavar="ID", default=None,
                     help="read-group IDs (@RG/RG:Z) for local inputs, one per file (-U, --interleaved) or per pair (-1/-2), in order")
    out.add_argument("--sample", default=None, metavar="NAME",
                     help="sample name written in the SM field of every @RG (default: the read-group ID)")
    out.add_argument("--sam", action="store_true", help="write SAM instead of BAM")
    out.add_argument("--compression", type=int, default=4, help="BGZF compression level 0-9")
    out.add_argument("--no-unal", action="store_true", help="suppress SAM records for unaligned reads")
    out.add_argument("--metrics", default=None, help="write a JSON report here")
    out.add_argument("--keep-going", action="store_true", help="continue with the next run if one fails")
    al = pa.add_argument_group("alignment (minimap2-style seeding/chaining, bowtie2-compatible scoring)")
    mode = al.add_mutually_exclusive_group()
    mode.add_argument("--end-to-end", dest="local", action="store_false", default=False)
    mode.add_argument("--local", dest="local", action="store_true")
    preset = al.add_mutually_exclusive_group()
    for name in ("very-fast", "fast", "sensitive", "very-sensitive"):
        preset.add_argument(f"--{name}", dest="preset", action="store_const", const=name)
        preset.add_argument(f"--{name}-local", dest="preset_local", action="store_const", const=name)
    al.add_argument("-D", type=int, default=None, help="consecutive failed extensions before giving up")
    al.add_argument("--max-occ", type=int, default=None, help="ignore minimizers occurring more often than this in the reference")
    al.add_argument("--chain-ratio", type=float, default=None, help="extend chains scoring at least this fraction of the best chain")
    al.add_argument("--max-ext", type=int, default=None, help="max candidate chains extended per read")
    al.add_argument("--score-min", default=None)
    al.add_argument("--ma", type=int, default=None)
    al.add_argument("--mp", type=_pair, default=None, help="MX,MN")
    al.add_argument("--np", type=int, default=None)
    al.add_argument("--rdg", type=_pair, default=None, help="read gap open,extend")
    al.add_argument("--rfg", type=_pair, default=None, help="reference gap open,extend")
    al.add_argument("--max-band", type=int, default=32, help="max DP band half-width (<=64)")
    pe = pa.add_argument_group("paired-end")
    pe.add_argument("-I", "--minins", type=int, default=None,
                    help="minimum fragment length (default: inferred from the data, as bwa/minimap2)")
    pe.add_argument("-X", "--maxins", type=int, default=None,
                    help="maximum fragment length (default: inferred from the data, at least 500)")
    ori = pe.add_mutually_exclusive_group()
    ori.add_argument("--fr", dest="orientation", action="store_const", const="fr")
    ori.add_argument("--rf", dest="orientation", action="store_const", const="rf")
    ori.add_argument("--ff", dest="orientation", action="store_const", const="ff")
    pe.add_argument("--no-mixed", action="store_true")
    pe.add_argument("--no-discordant", action="store_true")
    perf = pa.add_argument_group("performance")
    perf.add_argument("-p", "--threads", type=int, default=0, help="worker threads (0 = all cores)")
    perf.add_argument("--batch-size", type=int, default=32768, help="reads (or pairs) per batch")
    perf.add_argument("--gpu", choices=["auto", "on", "off", "emulate"], default="auto",
                      help="'emulate' runs the GPU batch code path on the CPU (testing)")
    perf.add_argument("--device", type=int, default=0, help="CUDA device ordinal")
    perf.add_argument("--preload", action="store_true", help="read the whole index in RAM before starting")
    perf.add_argument("--max-reads", type=int, default=0,
                      help="stop after this many reads (single-end) or pairs (paired-end) per input run/file; 0 = all")
    pa.add_argument("-q", "--quiet", action="store_true")
    pa.add_argument("-v", "--verbose", action="store_true")
    return p


# ---------------------------------------------------------------------- helpers

def _jobs_for_accession(acc: str, args) -> list[tuple[str, dict]]:
    """Return [(run, input_dict)] for an accession."""
    source = args.source
    have_tool = shutil.which(args.sra_tool) is not None
    extra = shlex.split(args.sra_tool_args)
    if os.path.exists(acc) or acc.endswith(".sra"):
        # local .sra file (e.g. downloaded with prefetch/wget): decode with sra-tools
        run = re.sub(r"\.sra(lite)?$", "", os.path.basename(acc))
        return [(run, {"type": "sra", "accession": acc, "tool": args.sra_tool, "layout": args.layout,
                       "rg": run, "extra": extra})]
    if source in ("auto", "ena"):
        try:
            runs = core.resolve(acc, args.ena_base)
        except Exception as e:  # network / unknown accession
            if source == "ena" or not (have_tool and RUN_RE.match(acc)):
                raise
            print(f"[sralign] ENA lookup failed for {acc} ({e}); using {args.sra_tool}", file=sys.stderr)
            runs = None
        if runs is not None:
            jobs = []
            for r in runs:
                lay = args.layout if args.layout != "auto" else r["layout"]
                urls = r["urls"]
                if not urls:
                    if source == "auto" and have_tool:
                        jobs.append((r["run"], {"type": "sra", "accession": r["run"], "tool": args.sra_tool,
                                                "layout": args.layout, "rg": r["run"], "extra": extra}))
                        continue
                    raise RuntimeError(f"run {r['run']} has no FASTQ at ENA (try --source sra-tools)")
                # ENA's MD5s are checked at the end of each download (corruption = hard error)
                md5 = (r.get("md5") or []) + ["", ""]
                if lay == "paired" and len(urls) >= 2:
                    jobs.append((r["run"], {"type": "paired", "r1": urls[0], "r2": urls[1], "rg": r["run"],
                                            "md5_1": md5[0] or None, "md5_2": md5[1] or None}))
                elif lay == "paired":
                    jobs.append((r["run"], {"type": "interleaved", "r1": urls[0], "rg": r["run"], "md5_1": md5[0] or None}))
                else:
                    jobs.append((r["run"], {"type": "single", "r1": urls[0], "rg": r["run"], "md5_1": md5[0] or None}))
            return jobs
    if not have_tool:
        raise RuntimeError(f"'{args.sra_tool}' not found in PATH (install sra-tools or use --source ena)")
    if not RUN_RE.match(acc):
        raise RuntimeError("with --source sra-tools, give run accessions (SRR/ERR/DRR); use 'sralign resolve' for others")
    return [(acc, {"type": "sra", "accession": acc, "tool": args.sra_tool, "layout": args.layout, "rg": acc,
                  "extra": extra})]


def _file_jobs(args) -> list[tuple[str, dict]]:
    def label(path):
        base = os.path.basename(path.rstrip("/"))
        return re.sub(r"(_R?[12])?(\.f(ast)?q)?(\.gz)?$", "", base) or "reads"

    jobs = []
    if args.r1 or args.r2:
        if not (args.r1 and args.r2) or len(args.r1) != len(args.r2):
            raise SystemExit("error: -1 and -2 must list the same number of files")
        for a, b in zip(args.r1, args.r2):
            jobs.append((label(a), {"type": "paired", "r1": a, "r2": b}))
    for u in args.unpaired or []:
        jobs.append((label(u), {"type": "single", "r1": u}))
    for f in args.interleaved or []:
        jobs.append((label(f), {"type": "interleaved", "r1": f}))
    if args.read_group:
        if len(args.read_group) != len(jobs):
            raise SystemExit(f"error: --read-group needs {len(jobs)} IDs (one per input), got {len(args.read_group)}")
        for (_, j), rg in zip(jobs, args.read_group):
            j["rg"] = rg
    return jobs


def _align_kwargs(args) -> dict:
    local = args.local or args.preset_local is not None
    preset = args.preset_local or args.preset or "sensitive"
    return dict(
        format="sam" if args.sam or (args.output or "").endswith(".sam") or args.output == "-" else "bam",
        compression=args.compression, local=local, preset=preset,
        max_occ=args.max_occ, max_fail=args.D, max_ext=args.max_ext, chain_ratio=args.chain_ratio,
        score_min=args.score_min, ma=args.ma, mp=args.mp, np=args.np, rdg=args.rdg, rfg=args.rfg,
        max_band=args.max_band, minins=args.minins, maxins=args.maxins, orientation=args.orientation or "auto",
        no_mixed=args.no_mixed, no_discordant=args.no_discordant, no_unal=args.no_unal,
        threads=args.threads, batch_size=args.batch_size, gpu=args.gpu, device=args.device,
        progress=not args.quiet, command_line=" ".join(["sralign"] + sys.argv[1:]),
        max_reads=args.max_reads,
    )


def cmd_align(args) -> int:
    core.set_verbosity(0 if args.quiet else (3 if args.verbose else 2))
    if args.sra:
        jobs = []
        for acc in args.sra:
            jobs.extend(_jobs_for_accession(acc, args))
    else:
        jobs = _file_jobs(args)
    if not jobs:
        raise SystemExit("error: no input (use --sra, -1/-2, -U or --interleaved)")
    if args.sample:
        for _, j in jobs:
            j["sm"] = args.sample
            j.setdefault("rg", args.sample)
    idx = core.Index(args.index, args.preload)
    kw = _align_kwargs(args)
    ext = ".sam" if kw["format"] == "sam" else ".bam"
    # group jobs into outputs
    if args.merge or len(jobs) == 1:
        out = args.output or (jobs[0][0] + ext if len(jobs) == 1 else "merged" + ext)
        groups = [(out, [j for _, j in jobs])]
    else:
        if args.output and args.output != "-":
            raise SystemExit("error: several runs: use --outdir (one BAM per run) or --merge with -o")
        os.makedirs(args.outdir, exist_ok=True)
        groups = [(os.path.join(args.outdir, run + ext), [j]) for run, j in jobs]
    reports = []
    rc = 0
    for out, js in groups:
        t0 = time.time()
        try:
            rep = core.align(idx, js, out, **kw)
        except Exception as e:
            print(f"[sralign] error while producing {out}: {e}", file=sys.stderr)
            rc = 1
            if args.keep_going:
                continue
            return rc
        rep = dict(rep)
        rep["output"] = out
        rep["wall_seconds"] = time.time() - t0
        reports.append(rep)
        if not args.quiet:
            sys.stderr.write(rep["summary"])
            sys.stderr.write(f"[sralign] {out}: {rep['records']} records in {rep['seconds']:.1f}s "
                             f"({rep['backend']}, {rep['net_bytes'] / 1e6:.1f} MB downloaded)\n")
    if args.metrics:
        with open(args.metrics, "w") as fh:
            json.dump(reports, fh, indent=2)
    return rc


def cmd_index(args) -> int:
    core.set_verbosity(0 if args.quiet else 2)
    core.build_index(args.fasta, args.output, args.k, args.w)
    return 0


def cmd_resolve(args) -> int:
    allruns = []
    for acc in args.accessions:
        for r in core.resolve(acc, args.ena_base):
            r = dict(r)
            r["query"] = acc
            allruns.append(r)
    if args.json:
        print(json.dumps(allruns, indent=2))
    else:
        print("query\trun\tlayout\treads\tbytes\turls")
        for r in allruns:
            print(f"{r['query']}\t{r['run']}\t{r['layout']}\t{r['read_count'] or ''}\t{r['bytes'] or ''}\t{';'.join(r['urls'])}")
    return 0


def cmd_gpu(args) -> int:
    print(f"compiled with CUDA support: {core.cuda_compiled()}")
    idx = core.Index(args.index)
    ok, msg = core.gpu_probe(idx, args.device)
    print(f"GPU available: {ok} ({msg})")
    return 0 if ok else 1


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    try:
        return {"align": cmd_align, "index": cmd_index, "resolve": cmd_resolve, "gpu-info": cmd_gpu}[args.cmd](args)
    except KeyboardInterrupt:
        return 130
    except RuntimeError as e:
        print(f"error: {e}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
