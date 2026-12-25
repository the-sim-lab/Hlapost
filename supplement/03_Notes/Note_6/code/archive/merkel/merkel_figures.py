#!/usr/bin/env python3
"""Merkel case figures (GSE118056): (a) allelic fraction beta per cell group and locus with 95% CrI,
(b) detection of allelic imbalance vs number of tumour cells, (c) per-allele expression per cell
(HLA gene UMIs/cell from the GEO matrix x allele share beta). Output: results/MCC/figures/"""
import glob
import json
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

S = Path("/data/lab/data/research/sc_benchmark")
R = S / "results/MCC"
F = R / "figures"
F.mkdir(exist_ok=True)
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "font.family": "DejaVu Sans"})
GROUPS = [("PBMC_immune", "PBMC\n(immune)"), ("tumor_sample_immune", "tumour-infiltrating\nimmune"), ("tumor_cell", "tumour\ncells")]
GC = {"PBMC_immune": "#2a78d6", "tumor_sample_immune": "#1baf7a", "tumor_cell": "#eb6834"}
b = {g: json.load(open(R / f"beta/{g}.json")) for g, _ in GROUPS}

# (a) beta per locus
fig, ax = plt.subplots(figsize=(5.2, 3.0))
for j, l in enumerate("ABC"):
    for k, (g, lab) in enumerate(GROUPS):
        x = b[g][l]["beta"]
        xx = j + (k - 1) * 0.22
        ax.errorbar(xx, x["beta_median"], yerr=[[x["beta_median"] - x["ci95"][0]], [x["ci95"][1] - x["beta_median"]]],
                    fmt="o", color=GC[g], ms=6, capsize=3, label=lab.replace("\n", " ") if j == 0 else None)
a0 = {l: b["PBMC_immune"][l]["beta"]["allele_a"] for l in "ABC"}
a1 = {l: b["PBMC_immune"][l]["call_allele"][1] if False else b["PBMC_immune"][l]["beta"]["allele_b"] for l in "ABC"}
ax.set_xticks(range(3), [f"HLA-{l}\n{a0[l]} vs {a1[l].split('*')[1]}" for l in "ABC"])
ax.axhline(0.5, color="#52514e", lw=0.8, ls="--")
ax.axhspan(0, 0.2, color="#f3f2ef", zorder=0)
ax.set_ylim(0, 1); ax.set_ylabel("β = share of first allele\n(posterior median, 95% CrI)")
ax.legend(frameon=False, fontsize=7.5, loc="upper right")
ax.set_title("Allele-specific HLA class I expression, MCC patient (GSE118056)", fontsize=9)
fig.tight_layout(); [fig.savefig(F / f"fig_mcc_beta_groups.{e}", dpi=300, bbox_inches="tight") for e in ("png", "pdf")]; plt.close(fig)

# (b) subsampled tumour cells
rows = []
for f in glob.glob(str(R / "beta/tumor_cell_c*.json")):
    n = int(os.path.basename(f).rsplit("_", 2)[1][1:])
    d = json.load(open(f))
    for l in "ABC":
        x = d[l].get("beta") if d[l] else None
        if x:
            rows.append(dict(n=n, locus=l, beta=x["beta_median"], lo=x["ci95"][0], hi=x["ci95"][1], call=x["ci95"][1] < 0.2 or x["ci95"][0] > 0.8))
d = pd.DataFrame(rows)
fig, ax = plt.subplots(figsize=(4.6, 3.0))
LC = {"A": "#7a7974", "B": "#eb6834", "C": "#9b59b6"}
for l in "ABC":
    s = d[d.locus == l]
    ax.scatter(np.log10(s.n) + {"A": -0.03, "B": 0, "C": 0.03}[l], s.beta, s=14, color=LC[l], label=f"HLA-{l} ({a0[l]})", alpha=0.8)
ax.axhline(0.5, color="#52514e", lw=0.8, ls="--"); ax.axhspan(0, 0.2, color="#f3f2ef", zorder=0)
ns = sorted(d.n.unique())
ax.set_xticks(np.log10(ns), [str(n) for n in ns]); ax.set_xlabel("tumour cells sampled (5 random draws each)")
ax.set_ylabel("β of first allele"); ax.set_ylim(0, 1); ax.legend(frameon=False, fontsize=7.5)
det = d.groupby(["locus", "n"]).call.mean().unstack()
ax.set_title("Imbalance detected (95% CrI outside 0.2–0.8): B " + f"{det.loc['B'].min():.0%}" + ", C " + f"{det.loc['C'].min():.0%}" + ", A " + f"{det.loc['A'].max():.0%}" + " of draws at every size", fontsize=7.5)
fig.tight_layout(); [fig.savefig(F / f"fig_mcc_beta_vs_cells.{e}", dpi=300, bbox_inches="tight") for e in ("png", "pdf")]; plt.close(fig)

# (c) per-allele expression per cell
m = pd.read_csv(S / "data/merkel/geo/GSE118056_raw.expMatrix.csv.gz", index_col=0)
ann = pd.read_csv(S / "data/merkel/geo/cell_annotation.tsv", sep="\t")
ann["col"] = ann.barcode + "-" + ann.library.map({"PBMC": "1", "Tumor": "2"})
expr = []
for g, lab in GROUPS:
    cols = ann[ann.cell_group == g].col
    cols = [c for c in cols if c in m.columns]
    for l in "ABC":
        mean_umi = float(m.loc[f"HLA-{l}", cols].mean())
        x = b[g][l]["beta"]
        expr.append(dict(group=lab.replace("\n", " "), locus=l, allele=x["allele_a"], umi=mean_umi * x["beta_median"]))
        expr.append(dict(group=lab.replace("\n", " "), locus=l, allele=x["allele_b"], umi=mean_umi * (1 - x["beta_median"])))
e = pd.DataFrame(expr)
e.to_csv(R / "figures/per_allele_expression.tsv", sep="\t", index=False)
fig, ax = plt.subplots(figsize=(6.4, 3.0))
alle = list(dict.fromkeys(e.allele))
w = 0.26
for k, (g, lab) in enumerate(GROUPS):
    s = e[e.group == lab.replace("\n", " ")].set_index("allele").loc[alle]
    ax.bar(np.arange(len(alle)) + (k - 1) * w, s.umi, width=w, color=GC[g], label=lab.replace("\n", " "))
ax.set_xticks(range(len(alle)), alle, rotation=30, ha="right"); ax.set_yscale("log")
ax.set_ylabel("allele UMIs per cell\n(gene UMIs × allele share)"); ax.legend(frameon=False, fontsize=7.5)
ax.set_title("Per-allele HLA class I expression", fontsize=9)
fig.tight_layout(); [fig.savefig(F / f"fig_mcc_allele_expression.{e_}", dpi=300, bbox_inches="tight") for e_ in ("png", "pdf")]; plt.close(fig)
print(e.pivot_table(index="allele", columns="group", values="umi").round(3))
