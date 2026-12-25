#!/usr/bin/env python3
"""Cell calling + cell-number subsampling for one extracted 10x sample (shared by every method).

Cells: Cell Ranger v2 rule on total reads per barcode (expected N = 3000: threshold = 10% of the
99th percentile of the top-N barcodes). Conditions written to results/<sample>/reads/:
  all_raw / all_umi           every called cell; _umi = one read per (cell barcode, UMI)
  c<N>_s<seed>_raw / _umi     N random called cells (N in CELLS, seeds 1,2), same reads as above
Read names keep <id>_<CB>_<UMI>. Writes results/<sample>/subsets.tsv (cells, reads, UMIs per condition)."""
import argparse
import gzip
import random
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path("/data/lab/data/research/sc_benchmark")
CELLS = [2000, 1000, 500, 200, 100, 50, 20]
ap = argparse.ArgumentParser()
ap.add_argument("--sample", required=True)
ap.add_argument("--expected", type=int, default=3000)
a = ap.parse_args()
pre = ROOT / "data/hla_reads" / a.sample
counts = [(l.split("\t")[0], int(l.split("\t")[1])) for l in gzip.open(f"{pre}.cb_counts.tsv.gz", "rt")]
top = np.array([c for _, c in counts[:a.expected]])
thr = np.percentile(top, 99) / 10
cells = [b for b, c in counts if c >= thr and "N" not in b]
cellset = set(cells)
reads = defaultdict(list)                       # CB -> [(umi, record)]
for i, line in enumerate(gzip.open(f"{pre}.hla.fastq.gz", "rt")):
    if i % 4 == 0:
        h = line
        rid, cb, umi = line[1:].strip().rsplit("_", 2)
    elif i % 4 == 1:
        s = line
    elif i % 4 == 3 and cb in cellset:
        reads[cb].append((umi, h + s + "+\n" + line))
out = ROOT / "results" / a.sample / "reads"
out.mkdir(parents=True, exist_ok=True)
rows = []


def write(cond, cbs):
    for mode in ("raw", "umi"):
        n = 0
        with gzip.open(out / f"{cond}_{mode}.fq.gz", "wt", compresslevel=3) as fh:
            for cb in cbs:
                seen = set()
                for umi, rec in reads.get(cb, ()):
                    if mode == "umi":
                        if umi in seen:
                            continue
                        seen.add(umi)
                    fh.write(rec)
                    n += 1
        rows.append(f"{cond}_{mode}\t{len(cbs)}\t{n}")


write("all", cells)
for n in CELLS:
    if n >= len(cells):
        continue
    for seed in (1, 2):
        write(f"c{n}_s{seed}", random.Random(seed * 1000003 + n).sample(cells, n))
(ROOT / "results" / a.sample / "subsets.tsv").write_text(
    f"# threshold {thr:.0f} reads/barcode, {len(cells)} called cells\ncondition\tcells\thla_reads\n" + "\n".join(rows) + "\n")
print(f"{a.sample}: {len(cells)} cells (threshold {thr:.0f} reads), {sum(len(v) for v in reads.values())} HLA reads in cells")
