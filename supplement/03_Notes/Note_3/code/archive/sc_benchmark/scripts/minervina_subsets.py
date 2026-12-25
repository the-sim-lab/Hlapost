#!/usr/bin/env python3
"""Minervina et al. 2022 (10x 5', PRJNA744851), Reactions 1-3 only (unique hashtag per donor): split extracted
HLA reads by participant (truth/test/minervina/cell_assignments.tsv), UMI-deduplicate, write per-participant
cell subsamples (all; 200/100/50/20/10 cells, seeds 1-2) to results/MIN_<participant>/reads/<cond>_umi.fq.gz
(+ subsets.tsv), and the truth table truth/test/minervina_truth.tsv in the sc_score format."""
import csv
import gzip
import random
from collections import defaultdict
from pathlib import Path

S = Path("/data/lab/data/research/sc_benchmark")
M = S / "truth/test/minervina"
RUN2RX = {"SRR15069749": "Reaction1", "SRR15124025": "Reaction2", "SRR15124026": "Reaction2", "SRR15069743": "Reaction3"}
cell2p = {}
for r in csv.DictReader(open(M / "cell_assignments.tsv"), delimiter="\t"):
    if r["reaction"] in ("Reaction1", "Reaction2", "Reaction3"):
        cell2p[(r["reaction"], r["cell_barcode"])] = r["participant"]
reads = defaultdict(lambda: defaultdict(dict))       # participant -> (rx, CB) -> UMI -> record
for run, rx in RUN2RX.items():
    with gzip.open(S / f"data/hla_reads/MIN_{run}.hla.fastq.gz", "rt") as fh:
        while True:
            h = fh.readline()
            if not h:
                break
            s = fh.readline(); fh.readline(); q = fh.readline()
            rid, cb, umi = h[1:].strip().rsplit("_", 2)
            p = cell2p.get((rx, cb))
            if p:
                reads[p][(rx, cb)].setdefault(umi, h + s + "+\n" + q)
typ = {r["participant"]: r for r in csv.DictReader(open(M / "hla_typing.tsv"), delimiter="\t")}
with open(S / "truth/test/minervina_truth.tsv", "w") as fh:
    fh.write("individual\tHLA-A_truth\tHLA-B_truth\tHLA-C_truth\ttruth_source\n")
    for p in sorted(reads):
        if p not in typ:
            continue
        t = typ[p]
        def fmt(l):
            hs = []
            for k in (f"HLA-{l}_1", f"HLA-{l}_2"):
                alts = t[k].split("/")
                hs.append("/".join(a if "*" in a else f"{l}*{a}" for a in alts))
            return "; ".join(hs)
        fh.write(f"{p}\t{fmt('A')}\t{fmt('B')}\t{fmt('C')}\tMinervina 2022 Supp Table 2 (One Lambda AllType NGS)\n")
for p, cells in sorted(reads.items()):
    if p not in typ:
        continue
    cl = sorted(cells)
    out = S / f"results/MIN_{p}/reads"
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    def write(cond, cs):
        n = 0
        with gzip.open(out / f"{cond}_umi.fq.gz", "wt", compresslevel=3) as fh:
            for c in cs:
                for rec in cells[c].values():
                    fh.write(rec); n += 1
        rows.append(f"{cond}_umi\t{len(cs)}\t{n}")
    write("all", cl)
    for n in (200, 100, 50, 20, 10):
        if n < len(cl):
            for seed in (1, 2):
                write(f"c{n}_s{seed}", random.Random(seed * 1009 + n).sample(cl, n))
    (out.parent / "subsets.tsv").write_text(f"# Minervina {p}: {len(cl)} cells with HLA reads\ncondition\tcells\thla_reads\n" + "\n".join(rows) + "\n")
    print(p, len(cl), "cells", rows[0].split("\t")[2], "UMIs (all)")
