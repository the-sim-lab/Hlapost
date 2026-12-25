#!/usr/bin/env python3
"""Merkel cell carcinoma (GSE118056): per-cell-group HLA read files (UMI-deduplicated) for beta estimation.
Groups from data/merkel/geo/cell_annotation.tsv (GEO expression matrix: -1 = PBMC, -2 = tumour library).
Also cell-number subsamples of tumour cells (N cells, seeds 1-5) to measure how many tumour cells are
needed to detect allelic imbalance. Output: results/MCC/reads/<group>.fq.gz"""
import gzip
import random
from collections import defaultdict
from pathlib import Path

ROOT = Path("/data/lab/data/research/sc_benchmark")
ann = {}
for i, l in enumerate(open(ROOT / "data/merkel/geo/cell_annotation.tsv")):
    if i:
        bc, lib, grp = l.split("\t")[:3]
        ann[(lib, bc)] = grp
runs = {"PBMC": ["SRR7692286", "SRR7692287"], "Tumor": ["SRR7692288", "SRR7692289"]}
reads = defaultdict(lambda: defaultdict(dict))          # group -> CB -> UMI -> record (first seen)
for lib, rr in runs.items():
    for r in rr:
        with gzip.open(ROOT / f"data/hla_reads/MCC_{r}.hla.fastq.gz", "rt") as fh:
            while True:
                h = fh.readline()
                if not h:
                    break
                s = fh.readline(); fh.readline(); q = fh.readline()
                rid, cb, umi = h[1:].strip().rsplit("_", 2)
                g = ann.get((lib, cb))
                if g:
                    reads[g][cb].setdefault(umi, h + s + "+\n" + q)
out = ROOT / "results/MCC/reads"
out.mkdir(parents=True, exist_ok=True)


def write(name, cbs, grp):
    n = 0
    with gzip.open(out / f"{name}.fq.gz", "wt") as fh:
        for cb in cbs:
            for rec in reads[grp][cb].values():
                fh.write(rec)
                n += 1
    return n


lines = ["condition\tcells\tumi_reads"]
for g in reads:
    lines.append(f"{g}\t{len(reads[g])}\t{write(g, list(reads[g]), g)}")
tc = sorted(reads["tumor_cell"])
for n in (2000, 1000, 500, 200, 100, 50):
    for seed in range(1, 6):
        pick = random.Random(seed * 7919 + n).sample(tc, n)
        lines.append(f"tumor_cell_c{n}_s{seed}\t{n}\t{write(f'tumor_cell_c{n}_s{seed}', pick, 'tumor_cell')}")
(ROOT / "results/MCC/groups.tsv").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
