#!/usr/bin/env python3
"""GSE120221 (Oetjen 2018 bone marrow, 10x 3' v2; Scisco amplicon truth): per-donor cell subsamples from the
BAM-derived HLA reads of g120_bam_fetch.sh. One library per donor is the test unit (donors C and S also have
technical/biological replicate libraries: C1 and S1 are used, the replicates are not pooled). Cells = the
author-filtered barcodes (GEO); reads UMI-deduplicated per cell. Same conditions as GSE205796 (all cells;
200/100/50/20/10 cells, seeds 1-2) -> results/<PREFIX>_<donor>/reads/<cond>_umi.fq.gz (+ subsets.tsv).
Env: G120_PREFIX = read-file prefix and output prefix (G120 = CDS-only reference, G120u = UTR reference)."""
import csv
import gzip
import os
import random
from collections import defaultdict
from pathlib import Path

S = Path("/data/lab/data/research/sc_benchmark")
PREFIX = os.environ.get("G120_PREFIX", "G120")
runs = list(csv.DictReader(open(S / "truth/test/gse120221/runs.tsv"), delimiter="\t"))
truth = {r["donor_label"] for r in csv.DictReader(open(S / "truth/test/gse120221/hla_truth.tsv"), delimiter="\t")}
use = {}                                   # donor -> library label
for r in runs:
    d, lab = r["donor_label"], r["sample_label"]
    if d in truth and (d not in use or lab in ("C1", "S1")):
        use[d] = lab
for d, lab in sorted(use.items()):
    fq = S / f"data/hla_reads/{PREFIX}_{lab}.hla.fastq.gz"
    if not fq.exists():
        print("missing", fq); continue
    cells = set(open(S / f"data/g120/{lab}.cells.txt").read().split())
    recs = defaultdict(dict)               # CB -> UMI -> record
    with gzip.open(fq, "rt") as fh:
        while True:
            h = fh.readline()
            if not h:
                break
            s = fh.readline(); fh.readline(); q = fh.readline()
            rid, cb, umi = h[1:].strip().rsplit("_", 2)
            if cb in cells:
                recs[cb].setdefault(umi, h + s + "+\n" + q)
    cl = sorted(recs)
    out = S / f"results/{PREFIX}_{d}/reads"
    out.mkdir(parents=True, exist_ok=True)
    rows = []

    def write(cond, cs):
        n = 0
        with gzip.open(out / f"{cond}_umi.fq.gz", "wt", compresslevel=3) as fh:
            for bc in cs:
                for rec in recs[bc].values():
                    fh.write(rec); n += 1
        rows.append(f"{cond}_umi\t{len(cs)}\t{n}")
    write("all", cl)
    for n in (200, 100, 50, 20, 10):
        if n < len(cl):
            for seed in (1, 2):
                write(f"c{n}_s{seed}", random.Random(seed * 1009 + n).sample(cl, n))
    (out.parent / "subsets.tsv").write_text(f"# GSE120221 donor {d} (library {lab}): {len(cl)} of {len(cells)} cells with HLA reads\n"
                                            "condition\tcells\thla_reads\n" + "\n".join(rows) + "\n")
    print(d, lab, f"{len(cl)}/{len(cells)} cells with HLA reads,", rows[0].split("\t")[2], "UMIs")
