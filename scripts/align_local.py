#!/usr/bin/env python3
"""Aligner avec sralign toutes les données locales d'un dossier.

Exemples
--------
    # tous les FASTQ d'un dossier contre un génome (l'index est construit au premier lancement)
    python align_local.py -r genome.fa.gz -i fastq/ -o bams/ -t 16

    # avec un index déjà construit, BAM triés + indexés (samtools requis), options sralign en plus
    python align_local.py -x genome.sri -i fastq/ -o bams/ --sort -- --very-sensitive -X 800

    # quelques fichiers précis, pour voir ce qui serait fait
    python align_local.py -r genome.fa -i run1_R1.fq.gz run1_R2.fq.gz run2.fq.gz --dry-run

Ce qui est reconnu dans --input (fichiers ou dossiers, parcourus récursivement avec --recursive) :
  * FASTQ simples ou compressés : .fastq .fq .fastq.gz .fq.gz
  * paires R1/R2, quel que soit le style de nommage :
      sample_R1.fastq.gz / sample_R2.fastq.gz      sample_1.fq / sample_2.fq
      sample_S1_L001_R1_001.fastq.gz (Illumina)    sample.R1.fq.gz, sample-1.fq.gz ...
    un fichier sans partenaire est traité en single-end ;
  * fichiers .sra déjà téléchargés (décodés à la volée par fastq-dump, sra-tools requis) ;
  * --interleaved : les FASTQ contiennent les deux mates à la suite.
  Plusieurs lignes de séquençage d'un même échantillon (L001, L002...) sont fusionnées dans
  un seul BAM, avec un @RG par ligne, sauf avec --no-merge-lanes.

Sorties dans --outdir : <échantillon>.bam (+ .bai si --sort), <échantillon>.log,
<échantillon>.json (métriques), et summary.tsv qui récapitule tous les échantillons.
Les échantillons dont le BAM existe déjà sont sautés (relance possible après interruption),
sauf avec --force.
"""
import argparse
import glob
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import time
from collections import OrderedDict

FASTQ_RE = re.compile(r"\.(fastq|fq)(\.gz|\.bz2)?$", re.I)
SRA_RE = re.compile(r"\.sra(lite)?$", re.I)
# sample + optional lane + mate number, e.g. foo_S1_L001_R1_001 / foo_R2 / foo.1 / foo-2
MATE_RE = re.compile(
    r"^(?P<sample>.+?)(?P<snum>[._-]S\d+)?(?P<lane>[._-]L\d{3})?[._-](?:R(?=[12]))?(?P<mate>[12])(?P<suffix>[._-]\d{3})?$",
    re.I,
)


def log(msg):
    print(f"[align_local] {msg}", file=sys.stderr, flush=True)


def strip_ext(name):
    return SRA_RE.sub("", FASTQ_RE.sub("", name))


# ---------------------------------------------------------------- input discovery

def collect_files(inputs, recursive):
    files = []
    for inp in inputs:
        if os.path.isdir(inp):
            pattern = os.path.join(inp, "**", "*") if recursive else os.path.join(inp, "*")
            for f in sorted(glob.glob(pattern, recursive=recursive)):
                if os.path.isfile(f) and (FASTQ_RE.search(f) or SRA_RE.search(f)):
                    files.append(os.path.abspath(f))
        elif os.path.isfile(inp):
            files.append(os.path.abspath(inp))
        else:
            sys.exit(f"erreur : {inp} introuvable")
    if not files:
        sys.exit("erreur : aucun fichier FASTQ ou .sra trouvé dans --input")
    return list(OrderedDict.fromkeys(files))


def group_samples(files, interleaved, merge_lanes):
    """Return OrderedDict sample -> list of units; a unit = dict(type, r1, r2, rg)."""
    samples = OrderedDict()
    mates = {}  # (sample, lane, suffix) -> {1: path, 2: path}
    singles = []
    for f in files:
        base = os.path.basename(f)
        if SRA_RE.search(base):
            name = strip_ext(base)
            samples.setdefault(name, []).append({"type": "sra", "r1": f, "rg": name})
            continue
        stem = strip_ext(base)
        m = MATE_RE.match(stem)
        if m and not interleaved:
            key = (os.path.dirname(f), m.group("sample"), (m.group("lane") or "").lstrip("._-"), m.group("suffix") or "")
            mates.setdefault(key, {})[int(m.group("mate"))] = f
        else:
            singles.append(f)
    for (d, sample, lane, _), pair in sorted(mates.items()):
        rg = f"{sample}.{lane}" if lane else sample
        name = sample if merge_lanes else rg
        if 1 in pair and 2 in pair:
            samples.setdefault(name, []).append({"type": "paired", "r1": pair[1], "r2": pair[2], "rg": rg})
        else:
            # lone mate file: single-end
            singles.extend(pair.values())
    for f in singles:
        name = strip_ext(os.path.basename(f))
        samples.setdefault(name, []).append({"type": "interleaved" if interleaved else "single", "r1": f, "rg": name})
    # keep lanes of a sample in a consistent layout
    for name, units in samples.items():
        kinds = {u["type"] for u in units}
        if len(kinds) > 1 and "sra" not in kinds:
            log(f"attention : {name} mélange {sorted(kinds)} ; chaque fichier sera aligné selon son propre layout")
    return samples


# ---------------------------------------------------------------- alignment

def sralign_supports(*options):
    """Which of `options` the installed `sralign align` knows (older releases lack some)."""
    try:
        help_text = subprocess.run(["sralign", "align", "--help"], capture_output=True, text=True).stdout
    except OSError:
        return set()
    return {o for o in options if o in help_text}


SUPPORTED = set()


def sralign_cmd(index, units, out, metrics, threads, extra, sam_to_stdout, sample):
    cmd = ["sralign", "align", "-x", index, "-p", str(threads), "--metrics", metrics, "--merge"]
    types = {u["type"] for u in units}
    if types == {"paired"}:
        cmd += ["-1", *[u["r1"] for u in units], "-2", *[u["r2"] for u in units]]
    elif types == {"single"}:
        cmd += ["-U", *[u["r1"] for u in units]]
    elif types == {"interleaved"}:
        cmd += ["--interleaved", *[u["r1"] for u in units]]
    elif types == {"sra"}:
        cmd += ["--sra", *[u["r1"] for u in units], "--source", "sra-tools"]
    else:
        return None
    if types != {"sra"} and "--read-group" in SUPPORTED:
        # one @RG per input file / lane (the .sra path names its run itself)
        cmd += ["--read-group", *[u["rg"] for u in units]]
    if "--sample" in SUPPORTED:
        cmd += ["--sample", sample]
    cmd += ["-o", "-" if sam_to_stdout else out]
    return cmd + extra


def run_sample(name, units, args, index):
    out = os.path.join(args.outdir, f"{name}.bam")
    metrics = os.path.join(args.outdir, f"{name}.json")
    logf = os.path.join(args.outdir, f"{name}.log")
    if os.path.exists(out) and not args.force:
        log(f"{name} : {out} existe déjà, sauté (--force pour refaire)")
        return load_summary(name, units, out, metrics, None)
    sort = args.sort
    units_by_type = OrderedDict()
    for u in units:
        units_by_type.setdefault(u["type"], []).append(u)
    if len(units_by_type) > 1:
        # mixed layouts: align each layout separately then merge with samtools
        if not shutil.which("samtools"):
            log(f"{name} : layouts mélangés et samtools absent ; seul le premier layout est aligné")
            units_by_type = OrderedDict([next(iter(units_by_type.items()))])
    parts = []
    t0 = time.time()
    with open(logf, "w") as lf:
        for k, (kind, us) in enumerate(units_by_type.items()):
            part = out if len(units_by_type) == 1 else os.path.join(args.outdir, f".{name}.part{k}.bam")
            met = metrics if len(units_by_type) == 1 else os.path.join(args.outdir, f".{name}.part{k}.json")
            cmd = sralign_cmd(index, us, part, met, args.threads, args.extra, sam_to_stdout=sort, sample=name)
            pretty = " ".join(shlex.quote(c) for c in cmd)
            if sort:
                pretty += f" | samtools sort -@ {max(1, args.threads // 4 or 1)} -m {args.sort_mem} -o {shlex.quote(part)} -"
            log(f"{name} : {pretty}")
            lf.write(pretty + "\n")
            lf.flush()
            if args.dry_run:
                continue
            tmp = part + ".tmp"
            if sort:
                p1 = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=lf)
                p2 = subprocess.run(["samtools", "sort", "-@", str(max(1, args.threads // 4 or 1)), "-m", args.sort_mem,
                                     "-T", tmp, "-o", tmp, "-"], stdin=p1.stdout, stderr=lf)
                p1.stdout.close()
                rc = p1.wait() or p2.returncode
            else:
                cmd[cmd.index("-o") + 1] = tmp
                rc = subprocess.run(cmd, stderr=lf).returncode
            if rc != 0:
                for f in glob.glob(tmp + "*"):
                    os.remove(f)
                log(f"{name} : ÉCHEC (code {rc}), voir {logf}")
                return {"sample": name, "status": f"failed ({rc})", "log": logf}
            os.replace(tmp, part)
            parts.append((part, met))
        if args.dry_run:
            return {"sample": name, "status": "dry-run"}
        if len(parts) > 1:
            mcmd = ["samtools", "merge", "-f", "-@", str(args.threads), out] + [p for p, _ in parts]
            if not sort:
                mcmd.insert(2, "-n")
            lf.write(" ".join(mcmd) + "\n")
            subprocess.run(mcmd, check=True, stderr=lf)
            reps = []
            for p, m in parts:
                with open(m) as fh:
                    reps.extend(json.load(fh))
                os.remove(p)
                os.remove(m)
            with open(metrics, "w") as fh:
                json.dump(reps, fh, indent=2)
        if sort and shutil.which("samtools"):
            subprocess.run(["samtools", "index", "-@", str(args.threads), out], check=True, stderr=lf)
    return load_summary(name, units, out, metrics, time.time() - t0)


def load_summary(name, units, out, metrics, seconds):
    row = OrderedDict(sample=name, status="ok", layout="+".join(sorted({u["type"] for u in units})),
                      files=len(units), reads=None, pairs=None, alignment_rate=None, concordant_rate=None,
                      library=None, seconds=round(seconds, 1) if seconds else None,
                      bam_mb=round(os.path.getsize(out) / 1e6, 1) if os.path.exists(out) else None, bam=out)
    try:
        with open(metrics) as fh:
            reps = json.load(fh)
    except (OSError, ValueError):
        return row
    reads = sum(r.get("reads", 0) for r in reps)
    pairs = sum(r.get("pairs", 0) for r in reps)
    row["reads"], row["pairs"] = reads or None, pairs or None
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
        if r.get("pair_models"):
            row["library"] = r["pair_models"][0].split(": ", 1)[-1].split(", concordant")[0]
    if rates:
        row["alignment_rate"] = round(sum(rates) / len(rates), 2)
    if conc:
        row["concordant_rate"] = round(sum(conc) / len(conc), 2)
    if seconds is None and reps:
        row["seconds"] = round(sum(r.get("seconds", 0) for r in reps), 1)
    return row


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ref = ap.add_mutually_exclusive_group(required=True)
    ref.add_argument("-r", "--reference", help="génome de référence FASTA (.gz accepté) ; l'index est construit si besoin")
    ref.add_argument("-x", "--index", help="index sralign déjà construit (.sri)")
    ap.add_argument("-i", "--input", nargs="+", required=True, help="fichiers et/ou dossiers de FASTQ / .sra")
    ap.add_argument("-o", "--outdir", default="sralign_out", help="dossier de sortie (défaut : sralign_out)")
    ap.add_argument("-t", "--threads", type=int, default=os.cpu_count() or 4)
    ap.add_argument("--recursive", action="store_true", help="parcourir les sous-dossiers")
    ap.add_argument("--interleaved", action="store_true", help="FASTQ entrelacés (mates consécutifs)")
    ap.add_argument("--no-merge-lanes", dest="merge_lanes", action="store_false",
                    help="un BAM par ligne de séquençage (L001, L002...) au lieu d'un par échantillon")
    ap.add_argument("--sort", action="store_true", help="trier par coordonnées et indexer (.bai) avec samtools")
    ap.add_argument("--sort-mem", default="768M", help="mémoire par thread pour samtools sort (défaut 768M)")
    ap.add_argument("--index-dir", default=None, help="où écrire l'index construit (défaut : à côté du génome)")
    ap.add_argument("--force", action="store_true", help="refaire les échantillons déjà alignés")
    ap.add_argument("--dry-run", action="store_true", help="afficher les commandes sans les lancer")
    ap.add_argument("extra", nargs=argparse.REMAINDER,
                    help="après '--' : options passées telles quelles à 'sralign align' (ex. -- --local -X 800)")
    args = ap.parse_args()
    args.extra = [a for a in args.extra if a != "--"]

    if not shutil.which("sralign"):
        sys.exit("erreur : la commande 'sralign' est introuvable (pip install sralign, ou pip install . dans le dépôt)")
    if args.sort and not shutil.which("samtools"):
        sys.exit("erreur : --sort demande samtools dans le PATH")
    SUPPORTED.update(sralign_supports("--read-group", "--sample", "--metrics"))
    if "--metrics" not in SUPPORTED:
        sys.exit("erreur : la commande 'sralign' trouvée dans le PATH ne répond pas correctement "
                 f"({shutil.which('sralign')})")
    missing = {"--read-group", "--sample"} - SUPPORTED
    if missing:
        log(f"attention : le sralign installé ({shutil.which('sralign')}) est trop ancien et ne connaît pas "
            f"{' '.join(sorted(missing))} : les BAM n'auront pas de @RG par échantillon/ligne. "
            "Réinstallez sralign depuis la dernière version du dépôt (python3 -m pip install -e .).")

    files = collect_files(args.input, args.recursive)
    samples = group_samples(files, args.interleaved, args.merge_lanes)
    if any(u["type"] == "sra" for us in samples.values() for u in us) and not shutil.which("fastq-dump"):
        sys.exit("erreur : des fichiers .sra ont été trouvés mais fastq-dump (sra-tools) est absent")
    log(f"{len(files)} fichier(s), {len(samples)} échantillon(s) :")
    for name, units in samples.items():
        desc = ", ".join(
            f"{u['type']}[{os.path.basename(u['r1'])}" + (f" + {os.path.basename(u['r2'])}" if u.get("r2") else "") + "]"
            for u in units
        )
        log(f"  {name} : {desc}")

    # index
    if args.index:
        index = args.index
        if not os.path.exists(index):
            sys.exit(f"erreur : index {index} introuvable")
    else:
        if not os.path.exists(args.reference):
            sys.exit(f"erreur : génome {args.reference} introuvable")
        stem = re.sub(r"\.(fa|fasta|fna)(\.gz)?$", "", os.path.basename(args.reference))
        index = os.path.join(args.index_dir or os.path.dirname(os.path.abspath(args.reference)), stem + ".sri")
        if os.path.exists(index) and os.path.getmtime(index) >= os.path.getmtime(args.reference):
            log(f"index existant réutilisé : {index}")
        else:
            log(f"construction de l'index {index}")
            if not args.dry_run:
                subprocess.run(["sralign", "index", args.reference, "-o", index], check=True)

    os.makedirs(args.outdir, exist_ok=True)
    rows = []
    for name, units in samples.items():
        rows.append(run_sample(name, units, args, index))

    if args.dry_run:
        return 0
    summary = os.path.join(args.outdir, "summary.tsv")
    cols = list(OrderedDict.fromkeys(k for r in rows for k in r))
    with open(summary, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join("" if r.get(c) is None else str(r.get(c)) for c in cols) + "\n")
    log(f"récapitulatif : {summary}")
    w = max(len(r["sample"]) for r in rows)
    for r in rows:
        extra = f"aligné {r['alignment_rate']}%" if r.get("alignment_rate") is not None else ""
        if r.get("concordant_rate") is not None:
            extra += f", concordant {r['concordant_rate']}%"
        log(f"  {r['sample']:<{w}}  {r['status']:<10} {extra}")
    return 1 if any(not str(r["status"]).startswith("ok") for r in rows) else 0


if __name__ == "__main__":
    sys.exit(main())
