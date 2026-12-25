#!/usr/bin/env python3
"""Merkel 6p LOH test, step 3: allele fractions of PBMC-heterozygous chr6 SNPs in PBMC immune cells vs tumour cells
(UMI-deduplicated, from merkel_6p_snps.sh), summarised by region and plotted along chr6.
AD from bcftools: AD[0] = REF, AD[1..] = ALT alleles in the order of the ALT column."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import binomtest, mannwhitneyu
D = "/data/lab/data/research/sc_benchmark/results/MCC/chr6"
def load(f):
    out = {}
    for l in open(f"{D}/{f}"):
        pos, ref, alt, ad = l.rstrip("\n").split("\t")
        out[int(pos)] = (ref, alt.split(","), [int(x) for x in ad.split(",")])
    return out
P, T = load("pbmc_ad.tsv"), load("tumor_ad.tsv")
rows = []
for pos, (ref, alts, c) in P.items():
    real = [a for a in alts if a != "<*>"]
    if not real or pos not in T:
        continue
    alt = real[0]; pr, pa = c[0], c[1 + alts.index(alt)]
    _, ta, tc = T[pos]; tr = tc[0]; tA = tc[1 + ta.index(alt)] if alt in ta else 0
    if pr + pa < 20 or tr + tA < 10:
        continue
    rows.append(dict(pos=pos, pbmc_ref=pr, pbmc_alt=pa, tum_ref=tr, tum_alt=tA, af_pbmc=pa / (pr + pa), af_tum=tA / (tr + tA)))
d = pd.DataFrame(rows)
d = d[(d.af_pbmc >= 0.2) & (d.af_pbmc <= 0.8)].copy()
def region(p):
    mb = p / 1e6
    return "6p distal (0-29.6 Mb)" if mb < 29.6 else "MHC (29.6-33.4 Mb)" if mb < 33.4 else "6p proximal (33.4-59.8 Mb)" if mb < 59.8 else "6q (>59.8 Mb)"
d["region"] = d.pos.map(region)
d["imb_pbmc"] = (d.af_pbmc - 0.5).abs(); d["imb_tum"] = (d.af_tum - 0.5).abs()
d["p_shift"] = [binomtest(int(r.tum_alt), int(r.tum_ref + r.tum_alt), r.af_pbmc).pvalue for r in d.itertuples()]
d.to_csv(f"{D}/snp_af_pbmc_tumor.tsv", sep="\t", index=False)
print(len(d), "informative heterozygous SNPs")
summ = []
for g, x in d.groupby("region"):
    summ.append(dict(region=g, n=len(x), median_imb_pbmc=x.imb_pbmc.median(), median_imb_tumour=x.imb_tum.median(),
                     frac_tumour_AF_lt0p1_or_gt0p9=((x.af_tum < 0.1) | (x.af_tum > 0.9)).mean(),
                     frac_sig_shift=(x.p_shift < 1e-3).mean(), mwu_p=mannwhitneyu(x.imb_tum, x.imb_pbmc).pvalue))
s = pd.DataFrame(summ); s.to_csv(f"{D}/region_summary.tsv", sep="\t", index=False)
pd.set_option("display.width", 200); print(s.round(4).to_string(index=False))
GENES = {"HLA-A": 29.94, "HLA-C": 31.27, "HLA-B": 31.35}
fig, axes = plt.subplots(2, 1, figsize=(10, 4.6), sharex=True)
for ax, col, lab in ((axes[0], "af_pbmc", "PBMC immune cells"), (axes[1], "af_tum", "tumour cells")):
    ax.scatter(d.pos / 1e6, d[col], s=6, alpha=0.6, c=np.where(d.p_shift < 1e-3, "#eb6834", "#2a78d6") if col == "af_tum" else "#7a7974")
    ax.axvspan(29.6, 33.4, color="#f3f2ef", zorder=0); ax.axvline(59.8, color="#52514e", lw=0.8, ls=":")
    for gname, mb in GENES.items():
        ax.axvline(mb, color="#9b59b6", lw=0.6)
    ax.set_ylabel(f"alt-allele fraction\n{lab}"); ax.set_ylim(-0.02, 1.02)
    ax.spines[["top", "right"]].set_visible(False)
axes[1].set_xlabel("chromosome 6 position (Mb, GRCh38); shaded = MHC, dotted = centromere; purple lines = HLA-A/C/B")
axes[0].set_title("Germline heterozygous SNPs (called in PBMC) – allele fractions in PBMC vs tumour cells (orange: tumour differs from PBMC, p<0.001)", fontsize=8.5)
fig.tight_layout(); [fig.savefig(f"{D}/../figures/fig_mcc_chr6_snp_af.{e}", dpi=300, bbox_inches="tight") for e in ("png", "pdf")]
m = d[(d.pos > 31.2e6) & (d.pos < 31.4e6)].sort_values("pos")
print("\nSNPs in the HLA-C/HLA-B interval (31.2-31.4 Mb):"); print(m[["pos", "af_pbmc", "af_tum", "tum_ref", "tum_alt", "p_shift"]].round(3).to_string(index=False))

# zoom on the MHC: tumour vs PBMC allele fraction per SNP (tumour depth >= 20)
z = d[(d.pos > 29.5e6) & (d.pos < 33.5e6) & ((d.tum_ref + d.tum_alt) >= 20)]
fig, ax = plt.subplots(figsize=(10, 3.2))
ax.vlines(z.pos / 1e6, z.af_pbmc, z.af_tum, color="#c9c8c4", lw=0.8)
ax.scatter(z.pos / 1e6, z.af_pbmc, s=10, color="#7a7974", label="PBMC immune cells")
ax.scatter(z.pos / 1e6, z.af_tum, s=12, color="#eb6834", label="tumour cells")
for gname, mb in GENES.items():
    ax.axvline(mb, color="#9b59b6", lw=0.8); ax.text(mb + {"HLA-A": 0, "HLA-C": -0.03, "HLA-B": 0.03}[gname], 1.04, gname, ha={"HLA-A": "center", "HLA-C": "right", "HLA-B": "left"}[gname], fontsize=7.5, color="#9b59b6")
ax.axvspan(31.20, 31.53, color="#fde9df", zorder=0)
ax.text(31.365, -0.12, "interval bounded by\nbalanced SNPs (≈31.20–31.53 Mb)", ha="center", fontsize=7, color="#b4542a")
ax.set_xlim(29.5, 33.5); ax.set_ylim(-0.2, 1.1); ax.set_xlabel("chromosome 6 (Mb), MHC region"); ax.set_ylabel("alt-allele fraction")
ax.legend(frameon=False, fontsize=7.5, loc="upper right"); ax.spines[["top", "right"]].set_visible(False)
ax.set_title("Allelic imbalance in tumour cells is confined to HLA-C/HLA-B; flanking MHC genes stay heterozygous", fontsize=9)
fig.tight_layout(); [fig.savefig(f"{D}/../figures/fig_mcc_mhc_snp_zoom.{e}", dpi=300, bbox_inches="tight") for e in ("png", "pdf")]
