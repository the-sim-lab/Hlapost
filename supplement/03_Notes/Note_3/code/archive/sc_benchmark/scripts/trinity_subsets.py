#!/usr/bin/env python3
"""GSE324622 (Ko lab scHH Trinity, 384 1000G LCLs, 10x 3' v3.1, 4 libraries DCK-sc39..42): split the extracted HLA
reads by the published per-cell demuxlet label (GEO SeuratMetadata, column BEST; library = column sample),
UMI-deduplicate, and write per-LCL cell subsamples exactly as gse205796_subsets.py (cells = labelled cells with
HLA reads; all cells; 200/100/50/20/10 cells, seeds 1-2) to results/TRI_<LCL>/reads/<cond>_umi.fq.gz (+ subsets.tsv).
Only LCLs in truth/test/gse324622/sc_truth.tsv (Abi-Rached 2018, complete class I) are written."""
import csv
import gzip
import random
from collections import defaultdict
from pathlib import Path

S = Path("/data/lab/data/research/sc_benchmark")
truth = {l.split("\t")[0] for l in open(S / "truth/test/gse324622/sc_truth.tsv")}
lab = defaultdict(dict)                    # library -> CB -> LCL
for r in csv.DictReader(gzip.open(S / "truth/test/gse324622/GSE324622_scHH_Trinity_Uninfected_SeuratMetadata.csv.gz", "rt", encoding="utf-8-sig")):
    if not r["BARCODE_NEW"]:              # one empty row in the GEO file
        continue
    lib = r["sample"].replace("DCK-sc", "TRI_sc")
    lab[lib][r["BARCODE_NEW"].split("_", 1)[1].rsplit("-", 1)[0]] = r["BEST"]
per = defaultdict(list)                    # LCL -> [(lib, CB)]
recs = {}
for lib in sorted(lab):
    rc = defaultdict(dict)                 # CB -> UMI -> record (labelled cells only)
    with gzip.open(S / f"data/hla_reads/{lib}.hla.fastq.gz", "rt") as fh:
        while True:
            h = fh.readline()
            if not h:
                break
            s = fh.readline(); fh.readline(); q = fh.readline()
            rid, cb, umi = h[1:].strip().rsplit("_", 2)
            if cb in lab[lib]:
                rc[cb].setdefault(umi, h + s + "+\n" + q)
    recs[lib] = rc
    for cb in rc:
        per[lab[lib][cb]].append((lib, cb))
    print(lib, f"{len(rc)}/{len(lab[lib])} labelled cells with HLA reads", flush=True)
n_out = 0
for l, cl in sorted(per.items()):
    if l not in truth:
        continue
    cl.sort()
    out = S / f"results/TRI_{l}/reads"
    out.mkdir(parents=True, exist_ok=True)
    rows = []

    def write(cond, cs):
        n = 0
        with gzip.open(out / f"{cond}_umi.fq.gz", "wt", compresslevel=3) as fh:
            for lib, bc in cs:
                for rec in recs[lib][bc].values():
                    fh.write(rec); n += 1
        rows.append(f"{cond}_umi\t{len(cs)}\t{n}")
    write("all", cl)
    for n in (200, 100, 50, 20, 10):
        if n < len(cl):
            for seed in (1, 2):
                write(f"c{n}_s{seed}", random.Random(seed * 1009 + n).sample(cl, n))
    (out.parent / "subsets.tsv").write_text(f"# GSE324622 {l}: {len(cl)} labelled cells with HLA reads\ncondition\tcells\thla_reads\n" + "\n".join(rows) + "\n")
    n_out += 1
print("LCLs written:", n_out)
