#!/usr/bin/env python3
"""GSE205796 (Ko lab scHi-HOST, 10x 3' v3.1, uninfected LCL pool, LGC libraries U1=SRR19609900, U2=SRR19609899):
split extracted HLA reads by the per-cell 1000G LCL label from GEO (GSE205796_Uninfected_SeuratMetadata),
UMI-deduplicate, and write per-LCL cell subsamples (all cells; 200/100/50/20/10 cells, seeds 1-2) to
results/GSE205796_<LCL>/reads/<cond>_umi.fq.gz (+ subsets.tsv), the layout sc_run_tools.sh / sc_score.py expect.
The barcode suffix (-1/-2) -> library mapping is chosen by barcode overlap."""
import csv
import gzip
import os
import random
from collections import defaultdict
from pathlib import Path

S = Path("/data/lab/data/research/sc_benchmark")
meta = list(csv.DictReader(gzip.open(S / "truth/test/GSE205796_Uninfected_SeuratMetadata.csv.gz", "rt", encoding="utf-8-sig")))
truth = {l.split("\t")[0] for l in open(S / "truth/test/gse205796_truth.tsv")}
cells = defaultdict(dict)                 # suffix -> barcode -> LCL
for r in meta:
    bc, suf = r["BARCODE"].rsplit("-", 1)
    cells[suf][bc] = r["LCL"]
libs = {}
LIBS = os.environ.get("LIBS", "GSE205796_U1,GSE205796_U2").split(",")
PREFIX = os.environ.get("OUTPREFIX", "GSE205796")
for lib in LIBS:
    recs = defaultdict(dict)              # CB -> UMI -> record
    with gzip.open(S / f"data/hla_reads/{lib}.hla.fastq.gz", "rt") as fh:
        while True:
            h = fh.readline()
            if not h:
                break
            s = fh.readline(); fh.readline(); q = fh.readline()
            rid, cb, umi = h[1:].strip().rsplit("_", 2)
            recs[cb].setdefault(umi, h + s + "+\n" + q)
    libs[lib] = recs
ov = {(lib, suf): sum(1 for b in cells[suf] if b in libs[lib]) / len(cells[suf]) for lib in libs for suf in cells}
print("barcode overlap (lib, suffix):", {k: round(v, 3) for k, v in ov.items()})
mapping = {lib: max(cells, key=lambda suf: ov[(lib, suf)]) for lib in libs}
assert len(set(mapping.values())) == 2, mapping
per = defaultdict(list)                   # LCL -> [(lib, CB)]
for lib, suf in mapping.items():
    for bc, l in cells[suf].items():
        if bc in libs[lib]:
            per[l].append((lib, bc))
for l, cl in sorted(per.items()):
    if l not in truth:
        continue
    out = S / f"results/{PREFIX}_{l}/reads"
    out.mkdir(parents=True, exist_ok=True)
    rows = []

    def write(cond, cs):
        n = 0
        with gzip.open(out / f"{cond}_umi.fq.gz", "wt", compresslevel=3) as fh:
            for lib, bc in cs:
                for rec in libs[lib][bc].values():
                    fh.write(rec); n += 1
        rows.append(f"{cond}_umi\t{len(cs)}\t{n}")
    write("all", cl)
    for n in (200, 100, 50, 20, 10):
        if n < len(cl):
            for seed in (1, 2):
                write(f"c{n}_s{seed}", random.Random(seed * 1009 + n).sample(cl, n))
    (out.parent / "subsets.tsv").write_text(f"# GSE205796 {l}: {len(cl)} labelled cells with HLA reads\ncondition\tcells\thla_reads\n" + "\n".join(rows) + "\n")
print("mapping", mapping, "LCLs written:", sum(1 for l in per if l in truth))
