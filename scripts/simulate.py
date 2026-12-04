#!/usr/bin/env python3
"""Simulate a reference genome and Illumina-like reads with ground truth.

Read names encode the true origin so that accuracy can be measured from any SAM/BAM:
    single-end : s{i}_{chrom}_{pos}_{strand}
    paired-end : p{i}_{chrom}_{pos1}_{strand1}_{pos2}_{strand2}
(pos = 1-based leftmost reference coordinate of each mate, strand = F or R;
 no ':' or '+' so that names survive NCBI's latf-load / fasterq-dump round trip)

Usage:
    simulate.py genome  --size 20000000 --chroms 4 -o genome.fa
    simulate.py reads   -r genome.fa -n 100000 --paired -o sample   # sample_1.fastq.gz / sample_2.fastq.gz
"""
import argparse
import gzip

import numpy as np

COMP = bytes.maketrans(b"ACGTN", b"TGCAN")
BASES = np.frombuffer(b"ACGT", dtype=np.uint8)


def revcomp(s: bytes) -> bytes:
    return s.translate(COMP)[::-1]


def make_genome(args):
    rng = np.random.default_rng(args.seed)
    per = args.size // args.chroms
    with open(args.output, "w") as fh:
        for c in range(args.chroms):
            seq = BASES[rng.integers(0, 4, per)].copy()
            # interspersed repeats: copy segments with ~2% divergence (multi-mapping reads)
            n_rep = int(per * args.repeat_frac / 2000)
            for _ in range(n_rep):
                L = int(rng.integers(300, 3000))
                src = int(rng.integers(0, per - L))
                dst = int(rng.integers(0, per - L))
                seg = seq[src:src + L].copy()
                mut = rng.random(L) < 0.02
                seg[mut] = BASES[rng.integers(0, 4, int(mut.sum()))]
                seq[dst:dst + L] = seg
            # a few exact tandem repeats
            for _ in range(max(1, per // 1_000_000)):
                unit = BASES[rng.integers(0, 4, int(rng.integers(50, 400)))]
                dst = int(rng.integers(0, per - 20000))
                rep = np.tile(unit, 20000 // len(unit))
                seq[dst:dst + len(rep)] = rep
            # N gaps
            for _ in range(max(1, per // 2_000_000)):
                dst = int(rng.integers(0, per - 5000))
                seq[dst:dst + int(rng.integers(100, 5000))] = ord("N")
            s = seq.tobytes().decode()
            fh.write(f">chr{c + 1}\n")
            for i in range(0, len(s), 80):
                fh.write(s[i:i + 80] + "\n")


def read_fasta(path):
    chroms = []
    name, buf = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    chroms.append((name, "".join(buf).encode()))
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip().upper())
    if name:
        chroms.append((name, "".join(buf).encode()))
    return chroms


CODE = np.full(256, 4, dtype=np.uint8)
for _i, _b in enumerate(b"ACGT"):
    CODE[_b] = _i
DEC = np.frombuffer(b"ACGTN", dtype=np.uint8)


def mutate(seq: bytes, rng, sub, ins, dele):
    """Apply sequencing errors (vectorised); returns (read bytes, qual bytes)."""
    arr = np.frombuffer(seq, dtype=np.uint8)
    n = len(arr)
    qual = np.clip(rng.normal(36, 4, n), 2, 41).astype(np.int64)
    psub = np.where(qual < 25, sub * 1.5, sub * 0.8)
    subm = rng.random(n) < psub
    codes = CODE[arr].astype(np.int64)
    alt = (codes + rng.integers(1, 4, n)) % 4
    codes = np.where(subm & (codes < 4), alt, codes)
    qual = np.where(subm, np.minimum(qual, 20), qual)
    out = DEC[codes]
    q = (qual + 33).astype(np.uint8)
    r = rng.random(n)
    ev = np.nonzero(r < ins + dele)[0]
    if len(ev) == 0:
        return out.tobytes(), q.tobytes()
    o, qq = bytearray(), bytearray()
    last = 0
    for e in ev:
        o += out[last:e].tobytes()
        qq += q[last:e].tobytes()
        if r[e] < dele:
            last = e + 1
        else:
            o.append(int(DEC[rng.integers(0, 4)]))
            qq.append(33 + 15)
            last = e
    o += out[last:].tobytes()
    qq += q[last:].tobytes()
    return bytes(o), bytes(qq)


def fix_len(read, qual, L):
    if len(read) >= L:
        return read[:L], qual[:L]
    return read + b"A" * (L - len(read)), qual + b"#" * (L - len(qual))


def make_reads(args):
    rng = np.random.default_rng(args.seed)
    chroms = read_fasta(args.reference)
    lens = np.array([len(s) for _, s in chroms], dtype=float)
    probs = lens / lens.sum()
    L = args.length
    opener = (lambda p: gzip.open(p, "wb", compresslevel=1)) if not args.plain else (lambda p: open(p, "wb"))
    ext = ".fastq" if args.plain else ".fastq.gz"
    if args.paired:
        f1, f2 = opener(args.output + "_1" + ext), opener(args.output + "_2" + ext)
    else:
        f1, f2 = opener(args.output + ext), None
    i = 0
    while i < args.n:
        ci = int(rng.choice(len(chroms), p=probs))
        name, seq = chroms[ci]
        frag = int(np.clip(rng.normal(args.insert, args.insert_sd), L, 3 * args.insert)) if args.paired else L
        if len(seq) <= frag + 10:
            continue
        st = int(rng.integers(0, len(seq) - frag))
        f = seq[st:st + frag]
        if f.count(b"N") > 0:
            continue
        fwd = rng.random() < 0.5
        if args.paired:
            # mate1 forward at st, mate2 reverse ending at st+frag (or swapped strands)
            a, b = f[:L], revcomp(f[-L:])
            pa, pb = st + 1, st + frag - L + 1
            sa, sb = "F", "R"
            if not fwd:
                a, b = revcomp(f[-L:]), f[:L]
                pa, pb = st + frag - L + 1, st + 1
                sa, sb = "R", "F"
            ra, qa = fix_len(*mutate(a, rng, args.sub, args.ins, args.dele), L)
            rb, qb = fix_len(*mutate(b, rng, args.sub, args.ins, args.dele), L)
            nm = f"p{i}_{name}_{pa}_{sa}_{pb}_{sb}"
            f1.write(b"@%s/1\n%s\n+\n%s\n" % (nm.encode(), ra, qa))
            f2.write(b"@%s/2\n%s\n+\n%s\n" % (nm.encode(), rb, qb))
        else:
            a = f if fwd else revcomp(f)
            ra, qa = fix_len(*mutate(a, rng, args.sub, args.ins, args.dele), L)
            nm = f"s{i}_{name}_{st + 1}_{'F' if fwd else 'R'}"
            f1.write(b"@%s\n%s\n+\n%s\n" % (nm.encode(), ra, qa))
        i += 1
    f1.close()
    if f2:
        f2.close()


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    g = sub.add_parser("genome")
    g.add_argument("--size", type=int, default=20_000_000)
    g.add_argument("--chroms", type=int, default=4)
    g.add_argument("--repeat-frac", type=float, default=0.05)
    g.add_argument("--seed", type=int, default=1)
    g.add_argument("-o", "--output", required=True)
    r = sub.add_parser("reads")
    r.add_argument("-r", "--reference", required=True)
    r.add_argument("-n", type=int, default=100_000, help="reads (single) or pairs (paired)")
    r.add_argument("--paired", action="store_true")
    r.add_argument("--length", type=int, default=100)
    r.add_argument("--insert", type=int, default=300)
    r.add_argument("--insert-sd", type=int, default=30)
    r.add_argument("--sub", type=float, default=0.005)
    r.add_argument("--ins", type=float, default=0.0002)
    r.add_argument("--dele", type=float, default=0.0002)
    r.add_argument("--seed", type=int, default=7)
    r.add_argument("--plain", action="store_true", help="write uncompressed FASTQ")
    r.add_argument("-o", "--output", required=True, help="output prefix")
    a = p.parse_args()
    make_genome(a) if a.cmd == "genome" else make_reads(a)


if __name__ == "__main__":
    main()
