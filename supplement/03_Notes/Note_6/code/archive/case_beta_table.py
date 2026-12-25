#!/usr/bin/env python3
"""Flatten the hlapost beta-pathway JSON outputs of the Merkel case study into one CSV per patient, plus the
arcasHLA quant allele fractions for patient 1. One row = cell group x locus."""
import csv
import json
import sys
from pathlib import Path

SC = Path("/data/lab/data/research/sc_benchmark/results")
OUT = Path(sys.argv[1])
COLS = ["patient", "group", "cells", "subsample_cells", "subsample_seed", "locus", "allele_a", "allele_b", "beta_median",
        "beta_mean", "ci95_lo", "ci95_hi", "clearly_imbalanced", "p_beta_outside_0.2_0.8", "informative_reads",
        "reads_prefer_a", "reads_prefer_b", "naive_beta", "locus_reads", "group_read_pairs", "source_json"]


def groups(tsv):
    if not tsv.exists():
        return {}
    rows = list(csv.reader(open(tsv), delimiter="\t"))
    head = rows[0]
    if "condition" in head:
        return {r[0]: r[1] for r in rows[1:]}
    return {r[0]: r[1] for r in rows if len(r) > 1}


def flatten(patient, beta_dir, gsize):
    out = []
    for f in sorted(beta_dir.glob("*.json")):
        if f.stem.endswith("_called"):
            continue
        d = json.load(open(f))
        g = f.stem
        sub, seed = "", ""
        if "_c" in g and g.split("_c")[-1].split("_s")[0].isdigit():
            base, rest = g.rsplit("_c", 1)
            sub, seed = rest.split("_s")
            g = base
        for loc in ("A", "B", "C"):
            v = d.get(loc)
            if not isinstance(v, dict) or not isinstance(v.get("beta"), dict):
                continue
            b = v["beta"]
            lo, hi = b["ci95"]
            out.append(dict(patient=patient, group=g, cells=gsize.get(g, ""), subsample_cells=sub, subsample_seed=seed,
                            locus=loc, allele_a=b["allele_a"], allele_b=b["allele_b"], beta_median=round(b["beta_median"], 4),
                            beta_mean=round(b["beta_mean"], 4), ci95_lo=round(lo, 4), ci95_hi=round(hi, 4),
                            clearly_imbalanced=hi < 0.2 or lo > 0.8,
                            **{"p_beta_outside_0.2_0.8": round(b["p_beta_below_0p2_or_above_0p8"], 4)},
                            informative_reads=b["informative_reads"], reads_prefer_a=b["reads_prefer_a"],
                            reads_prefer_b=b["reads_prefer_b"], naive_beta="" if b["naive_beta"] is None else round(b["naive_beta"], 4), locus_reads=b["n_reads"],
                            group_read_pairs=d.get("n_pairs", ""), source_json=str(f)))
    return out


p1 = flatten("GSE118056 patient 1", SC / "MCC/beta", groups(SC / "MCC/groups.tsv"))
p2 = flatten("GSE117988 patient 2", SC / "G117/beta", groups(SC / "G117/groups.tsv"))
for name, rows in [("case_patient1_GSE118056_beta.csv", p1), ("case_patient2_GSE117988_beta.csv", p2)]:
    with open(OUT / name, "w", newline="") as fh:
        w = csv.DictWriter(fh, COLS)
        w.writeheader()
        w.writerows(rows)

# arcasHLA quant (patient 1): allele fractions per group / subsample
arc = []
for d in sorted((SC / "MCC/arcas").iterdir()):
    f = next(d.glob("*.quant.alleles.tsv"), None) if d.is_dir() else None
    if not f:
        continue
    for r in csv.DictReader(open(f), delimiter="\t"):
        arc.append(dict(group=d.name, **r))
if arc:
    with open(OUT / "case_patient1_arcasHLA_quant_alleles.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, list(arc[0].keys()))
        w.writeheader()
        w.writerows(arc)
print(len(p1), len(p2), len(arc))
