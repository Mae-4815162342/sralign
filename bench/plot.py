#!/usr/bin/env python3
"""Plot benchmark results: dataset size on X, one metric on Y, one curve per pipeline.

    python bench/plot.py results.jsonl -o docs/benchmark
Produces one PNG per (metric, layout) plus an overview grid and a markdown table.
"""
import argparse
import json
import os
from collections import defaultdict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker  # noqa: E402,F401

STYLE = {
    "sralign": dict(color="#d62728", marker="o", lw=2.6, zorder=5),
    "fasterq-dump+bowtie2": dict(color="#1f77b4", marker="s", lw=1.6),
    "fasterq-dump+bwa": dict(color="#2ca02c", marker="^", lw=1.6),
    "wget+fasterq-dump+bowtie2": dict(color="#1f77b4", marker="s", lw=1.6, ls="--", mfc="white"),
    "wget+fasterq-dump+bwa": dict(color="#2ca02c", marker="^", lw=1.6, ls="--", mfc="white"),
    "fasterq-dump+minimap2": dict(color="#9467bd", marker="D", lw=1.6),
    "wget+fasterq-dump+minimap2": dict(color="#9467bd", marker="D", lw=1.6, ls="--", mfc="white"),
}
METRICS = [
    ("wall_s", "Temps d'exécution (s)", 1.0, False),
    ("peak_rss_bytes", "Pic de mémoire RAM (Mo)", 1e-6, False),
    ("peak_disk_bytes", "Pic d'espace disque (Mo)", 1e-6, True),
    ("sensitivity", "Accuracy : reads correctement alignés (%)", 100.0, False),
    ("q10_precision", "Précision à MAPQ ≥ 10 (%)", 100.0, False),
]
LAYOUT = {"se": "single-end", "pe": "paired-end"}


def load(path):
    rows = [json.loads(l) for l in open(path) if l.strip()]
    # average repeats
    agg = defaultdict(list)
    for r in rows:
        agg[(r["layout"], r["pipeline"], r["dataset"])].append(r)
    out = []
    for (lay, pipe, ds), rs in agg.items():
        m = dict(rs[0])
        for k in ("wall_s", "peak_rss_bytes", "peak_disk_bytes", "sensitivity", "q10_precision", "precision"):
            vals = [r[k] for r in rs if r.get(k) is not None]
            m[k] = sum(vals) / len(vals) if vals else None
        out.append(m)
    return out


def xval(r):
    return (r["fastq_gz_bytes"] or 0) / 1e6


def series(rows, layout, metric, scale):
    s = defaultdict(list)
    for r in rows:
        if r["layout"] == layout and r.get(metric) is not None:
            s[r["pipeline"]].append((xval(r), r[metric] * scale, r))
    for k in s:
        s[k].sort(key=lambda t: t[0])
    return s


def draw(ax, rows, layout, metric, label, scale, logy):
    s = series(rows, layout, metric, scale)
    for pipe in STYLE:
        if pipe not in s:
            continue
        xs = [t[0] for t in s[pipe]]
        ys = [t[1] for t in s[pipe]]
        ax.plot(xs, ys, label=pipe, ms=6, **STYLE[pipe])
    ax.set_xscale("log")
    if logy:
        ax.set_yscale("log")
    else:
        fmt = matplotlib.ticker.ScalarFormatter(useOffset=False)
        fmt.set_scientific(False)
        ax.yaxis.set_major_formatter(fmt)
        if metric in ("wall_s", "peak_rss_bytes"):
            ax.set_ylim(bottom=0)
        else:
            lo, hi = ax.get_ylim()
            if hi - lo < 0.5:  # avoid magnifying differences of a few reads
                mid = (hi + lo) / 2
                ax.set_ylim(min(mid - 0.25, lo), min(100.0, max(mid + 0.25, hi)))
    ax.set_xlabel("Taille du jeu de données (Mo de FASTQ.gz)")
    ax.set_ylabel(label)
    ax.set_title(f"{label.split(' (')[0]} — {LAYOUT[layout]}", fontsize=11)
    ax.grid(True, which="both", alpha=0.3)


def table(rows):
    lines = ["| layout | reads/paires | FASTQ.gz (Mo) | pipeline | temps (s) | RAM pic (Mo) | disque pic (Mo) | accuracy (%) | précision MAPQ≥10 (%) |",
             "|---|---:|---:|---|---:|---:|---:|---:|---:|"]
    order = list(STYLE)
    for r in sorted(rows, key=lambda r: (r["layout"], r["n"] or 0, order.index(r["pipeline"]) if r["pipeline"] in order else 9)):
        lines.append(
            f"| {r['layout']} | {r['n']} | {xval(r):.1f} | {r['pipeline']} | {r['wall_s']:.1f} | {r['peak_rss_bytes'] / 1e6:.0f} | "
            f"{r['peak_disk_bytes'] / 1e6:.0f} | {100 * (r.get('sensitivity') or 0):.2f} | {100 * (r.get('q10_precision') or 0):.3f} |"
        )
    return "\n".join(lines)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("results")
    p.add_argument("-o", "--outdir", default="benchmark_plots")
    a = p.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    rows = load(a.results)
    layouts = [l for l in ("se", "pe") if any(r["layout"] == l for r in rows)]
    for metric, label, scale, logy in METRICS:
        for lay in layouts:
            fig, ax = plt.subplots(figsize=(6.4, 4.6))
            draw(ax, rows, lay, metric, label, scale, logy)
            ax.legend(fontsize=8)
            fig.tight_layout()
            fig.savefig(os.path.join(a.outdir, f"{metric}_{lay}.png"), dpi=130)
            plt.close(fig)
    fig, axes = plt.subplots(len(layouts), len(METRICS), figsize=(5.2 * len(METRICS), 4.3 * len(layouts)), squeeze=False)
    for i, lay in enumerate(layouts):
        for j, (metric, label, scale, logy) in enumerate(METRICS):
            draw(axes[i][j], rows, lay, metric, label, scale, logy)
    h, l = axes[0][0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=min(len(l), 7), fontsize=11, frameon=False)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(os.path.join(a.outdir, "overview.png"), dpi=110)
    with open(os.path.join(a.outdir, "results_table.md"), "w") as fh:
        fh.write(table(rows) + "\n")
    print(f"plots written to {a.outdir}")


if __name__ == "__main__":
    main()
