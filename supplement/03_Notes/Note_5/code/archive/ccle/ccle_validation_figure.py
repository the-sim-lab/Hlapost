#!/usr/bin/env python3
"""CCLE DNA validation of hlapost zygosity and beta (re-written 2026-10-27 from ccle_locus_table.tsv; the original
plotting script was not kept). DNA truth = DepMap 24Q4 allele-specific absolute copy number at HLA-A/B/C.
  zygosity: DNA minor-allele CN = 0 -> expect homozygous call; minor fraction 1/4 or 1/3 -> imbalanced but heterozygous;
            1/2 -> balanced heterozygous.
  beta:     at loci called heterozygous with DNA minor fraction > 0, RNA minor-allele share beta vs DNA minor fraction.
Usage: ccle_validation_figure.py <ccle_locus_table.tsv> <out_dir>
Writes fig_ccle_validation.{png,pdf}, ccle_zygosity_agreement.csv, ccle_beta_vs_dna.csv, ccle_gold_standard_loh.csv,
ccle_het_loci_beta.csv and ccle_stats.txt."""
import csv
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import spearmanr

table, out = Path(sys.argv[1]), Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
rows = list(csv.DictReader(open(table), delimiter="\t"))
for r in rows:
    r["frac"] = round(float(r["dna_minor_frac"]), 3)
    r["het"] = r["het"] == "True"
    r["cat"] = "lost" if r["frac"] == 0 else "balanced" if r["frac"] == 0.5 else "imbalanced"

# ---- zygosity agreement -------------------------------------------------------------------------------------------
CATS = [("lost", "DNA: one allele lost\n(minor CN = 0)", False), ("imbalanced", "DNA: imbalanced\nheterozygous", True),
        ("balanced", "DNA: balanced\nheterozygous", True)]
zyg = []
for c, label, expect_het in CATS:
    sub = [r for r in rows if r["cat"] == c]
    n_het = sum(r["het"] for r in sub)
    agree = n_het if expect_het else len(sub) - n_het
    zyg.append(dict(dna_state=label.replace("\n", " "), expected_call="heterozygous" if expect_het else "homozygous",
                    n_loci=len(sub), called_heterozygous=n_het, called_homozygous=len(sub) - n_het, agree=agree,
                    agree_frac=round(agree / len(sub), 3)))
with open(out / "ccle_zygosity_agreement.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(zyg[0]))
    w.writeheader(); w.writerows(zyg)

gold = [r for r in rows if r["gold"]]
with open(out / "ccle_gold_standard_loh.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, ["line", "gold", "locus", "dna_total", "dna_minor", "tclp", "call", "het", "agree"])
    w.writeheader()
    for r in gold:
        w.writerow({k: r[k] for k in ["line", "gold", "locus", "dna_total", "dna_minor", "tclp", "call", "het"]} |
                   {"agree": (not r["het"]) if r["frac"] == 0 else r["het"]})


# ---- beta vs DNA ----------------------------------------------------------------------------------------------------
def minor_ci(r):
    """ci in the table refers to allele_a; return it on the minor-allele scale."""
    if not r["ci"]:
        return "", ""
    lo, hi = json.loads(r["ci"])
    b = float(r["beta_minor"])
    if abs((lo + hi) / 2 - b) > abs((1 - (lo + hi) / 2) - b):
        lo, hi = 1 - hi, 1 - lo
    return round(lo, 4), round(hi, 4)


het = [r for r in rows if r["het"] and r["frac"] > 0 and r["beta_minor"]]
with open(out / "ccle_het_loci_beta.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, ["line", "locus", "call", "dna_total", "dna_minor", "dna_minor_frac", "beta_minor",
                            "ci95_lo", "ci95_hi", "informative_reads"])
    w.writeheader()
    for r in het:
        lo, hi = minor_ci(r)
        w.writerow(dict(line=r["line"], locus=r["locus"], call=r["call"], dna_total=r["dna_total"], dna_minor=r["dna_minor"],
                        dna_minor_frac=r["frac"], beta_minor=round(float(r["beta_minor"]), 4), ci95_lo=lo, ci95_hi=hi,
                        informative_reads=r["inf"]))
x = np.array([r["frac"] for r in het])
y = np.array([float(r["beta_minor"]) for r in het])
rho, p = spearmanr(x, y)
LEV = [(0.25, "1/4"), (0.333, "1/3"), (0.5, "1/2")]
bv = []
for v, lab in LEV:
    s = y[np.isclose(x, v, atol=0.01)]
    bv.append(dict(dna_minor_fraction=lab, expected_beta=round(v, 3), n_loci=len(s), beta_median=round(float(np.median(s)), 3),
                   beta_q1=round(float(np.percentile(s, 25)), 3), beta_q3=round(float(np.percentile(s, 75)), 3)))
with open(out / "ccle_beta_vs_dna.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(bv[0]))
    w.writeheader(); w.writerows(bv)

lines = len({r["line"] for r in rows})
stats = [f"cell lines: {lines}; loci: {len(rows)}",
         *[f"{z['dna_state']}: {z['agree']}/{z['n_loci']} agree ({z['expected_call']})" for z in zyg],
         f"gold-standard LOH lines (DASH): {sum((not r['het']) for r in gold)}/{len(gold)} loci called homozygous",
         f"heterozygous loci with DNA minor fraction > 0: n = {len(het)}; Spearman rho = {rho:.3f}, p = {p:.2g}",
         *[f"DNA minor fraction {b['dna_minor_fraction']}: n = {b['n_loci']}, beta median {b['beta_median']} (IQR {b['beta_q1']}-{b['beta_q3']})" for b in bv]]
open(out / "ccle_stats.txt", "w").write("\n".join(stats) + "\n")
print("\n".join(stats))

# ---- figure ---------------------------------------------------------------------------------------------------------
HOM, HET, INK, MUTED, GRID = "#eb6834", "#2a78d6", "#1f1f1d", "#5c5c57", "#e6e5e0"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#8a8a85", "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED})
fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 3.9), gridspec_kw={"width_ratios": [1, 1.15]})
xs = np.arange(len(zyg))
hom = np.array([z["called_homozygous"] / z["n_loci"] for z in zyg])
a1.bar(xs, hom, color=HOM, width=0.72, label="called homozygous", linewidth=0)
a1.bar(xs, 1 - hom, bottom=hom, color=HET, width=0.72, label="called heterozygous", linewidth=0)
for i, z in enumerate(zyg):
    a1.text(i, 1.025, f"{z['agree']}/{z['n_loci']} agree", ha="center", va="bottom", color=INK)
a1.set_xticks(xs, [c[1] for c in CATS], fontsize=8.5)
a1.set_ylim(0, 1.12); a1.set_ylabel("fraction of loci")
a1.set_title(f"Zygosity vs DNA copy number ({lines} lines × 3 loci)", color=INK, fontsize=10)
a1.legend(frameon=False, loc="center right", bbox_to_anchor=(1.0, 0.55), fontsize=8.5)

rng = np.random.default_rng(1)
data = [y[np.isclose(x, v, atol=0.01)] for v, _ in LEV]
a2.boxplot(data, positions=range(3), widths=0.5, showfliers=False,
           medianprops=dict(color=HOM, linewidth=1.5), boxprops=dict(color=INK), whiskerprops=dict(color=INK), capprops=dict(color=INK))
for i, d in enumerate(data):
    a2.scatter(i + rng.uniform(-0.17, 0.17, len(d)), d, s=12, color=HET, alpha=0.55, linewidths=0, zorder=3)
a2.plot(range(3), [v for v, _ in LEV], "--o", color=HOM, ms=5, lw=1.2, label="expected (equal expression per copy)", zorder=4)
a2.set_xticks(range(3), [f"{lab}\n(n={len(d)})" for (_, lab), d in zip(LEV, data)])
a2.set_ylim(0, 0.6); a2.set_ylabel("RNA minor-allele share β (hlapost)")
a2.set_xlabel("DNA minor-allele copy fraction (DepMap)")
a2.set_title(f"Heterozygous loci: Spearman ρ = {rho:.2f}, p = {p:.1e}".replace("e-0", "e-"), color=INK, fontsize=10)
a2.legend(frameon=False, loc="lower right", fontsize=8.5)
for ax in (a1, a2):
    ax.grid(axis="y", color=GRID, lw=0.8); ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(out / f"fig_ccle_validation.{ext}", dpi=300)
