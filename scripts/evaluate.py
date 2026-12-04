#!/usr/bin/env python3
"""Measure alignment accuracy against simulated ground truth (see simulate.py).

A read is *correct* when its primary alignment is on the true chromosome and strand
and its leftmost position is within --tol bp of the truth (soft clips are added back).
Prints / returns a dict with: reads, aligned, correct, sensitivity (= correct / reads),
precision (= correct / aligned), and the same at MAPQ >= 10 (q10_*).
"""
import argparse
import json
import sys

import pysam


def truth_of(name: str, is_read2: bool):
    # names may have been prefixed by an SRA spot id ("SRRSIM1.12 p3_...") or suffixed
    name = name.split()[-1] if " " in name else name
    f = name.split("_")
    if f[0].startswith("p"):
        chrom = f[1]
        return (chrom, int(f[4]), f[5]) if is_read2 else (chrom, int(f[2]), f[3])
    return f[1], int(f[2]), f[3]


def evaluate(path: str, tol: int = 20) -> dict:
    n = aligned = correct = q_al = q_ok = 0
    mode = "rb" if path.endswith(".bam") else "r"
    with pysam.AlignmentFile(path, mode, check_sq=False) as fh:
        for r in fh:
            if r.is_secondary or r.is_supplementary:
                continue
            n += 1
            if r.is_unmapped:
                continue
            aligned += 1
            chrom, pos, strand = truth_of(r.query_name, r.is_read2)
            start = r.reference_start + 1
            cig = r.cigartuples or []
            if cig and cig[0][0] == 4:
                start -= cig[0][1]
            ok = (r.reference_name == chrom and abs(start - pos) <= tol and ("R" if r.is_reverse else "F") == strand)
            correct += ok
            if r.mapping_quality >= 10:
                q_al += 1
                q_ok += ok
    return {
        "reads": n,
        "aligned": aligned,
        "correct": correct,
        "aligned_rate": aligned / n if n else 0.0,
        "sensitivity": correct / n if n else 0.0,
        "precision": correct / aligned if aligned else 0.0,
        "q10_aligned": q_al,
        "q10_precision": q_ok / q_al if q_al else 0.0,
        "q10_sensitivity": q_ok / n if n else 0.0,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("alignments", nargs="+")
    p.add_argument("--tol", type=int, default=20)
    a = p.parse_args()
    out = {f: evaluate(f, a.tol) for f in a.alignments}
    json.dump(out, sys.stdout, indent=2)
    print()
