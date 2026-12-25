#!/usr/bin/env python3
"""Result tables of the beta simulation that are quoted in BETA_SIMULATION_DESCRIPTION.md (Table 1) but were only
computed ad hoc before. From per_mixture.tsv:
  beta_sim_table1_by_depth.csv        per depth: informative reads, MAE, MAE / binomial floor, bias, 95% coverage,
                                      detection (beta <= 0.05, beta = 0.1, beta = 0.2), false positives (beta >= 0.35)
  beta_sim_by_depth_and_beta.csv      the same per depth x true beta
"Clearly imbalanced" = upper 95% bound < 0.2 (fixed before the simulation).
Binomial floor = sqrt(2/pi) * sqrt(beta (1 - beta) / n_informative), the expected |error| of an ideal estimator.
Usage: beta_sim_tables.py <per_mixture.tsv> <out_dir>"""
import csv
import sys
from pathlib import Path

import numpy as np

src, out = Path(sys.argv[1]), Path(sys.argv[2])
rows = [r for r in csv.DictReader(open(src), delimiter="\t") if r["est"] != "nan"]
for r in rows:
    for k in ("beta_true", "est", "lo", "hi", "informative"):
        r[k] = float(r[k])
    r["called"] = r["hi"] < 0.2
    r["err"] = r["est"] - r["beta_true"]
    r["floor"] = np.sqrt(2 / np.pi) * np.sqrt(r["beta_true"] * (1 - r["beta_true"]) / max(r["informative"], 1))
    r["covered"] = r["lo"] <= r["beta_true"] <= r["hi"]


def rate(sel):
    return (f"{100 * np.mean([r['called'] for r in sel]):.1f}% ({sum(r['called'] for r in sel)}/{len(sel)})") if sel else ""


def stats(s):
    return dict(n=len(s), informative_reads_median=int(np.median([r["informative"] for r in s])),
                MAE=round(np.mean([abs(r["err"]) for r in s]), 4),
                MAE_over_binomial_floor=round(np.mean([abs(r["err"]) for r in s]) / np.mean([r["floor"] for r in s]), 2),
                bias=round(np.mean([r["err"] for r in s]), 4),
                coverage95=f"{100 * np.mean([r['covered'] for r in s]):.1f}%")


depths = sorted({int(r["depth"]) for r in rows})
betas = sorted({float(r["beta_target"]) for r in rows})
t1, t2 = [], []
for d in depths:
    s = [r for r in rows if int(r["depth"]) == d]
    t1.append(dict(HLA_read_pairs=d, **stats(s),
                   detected_beta_le_0_05=rate([r for r in s if float(r["beta_target"]) <= 0.05]),
                   detected_beta_0_1=rate([r for r in s if float(r["beta_target"]) == 0.1]),
                   called_beta_0_2_boundary=rate([r for r in s if float(r["beta_target"]) == 0.2]),
                   false_positive_beta_ge_0_35=rate([r for r in s if float(r["beta_target"]) >= 0.35])))
    for b in betas:
        sb = [r for r in s if float(r["beta_target"]) == b]
        t2.append(dict(HLA_read_pairs=d, true_beta=b, **stats(sb), called_clearly_imbalanced=rate(sb)))
for name, data in [("beta_sim_table1_by_depth.csv", t1), ("beta_sim_by_depth_and_beta.csv", t2)]:
    with open(out / name, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(data[0]))
        w.writeheader(); w.writerows(data)
for r in t1:
    print(r)
