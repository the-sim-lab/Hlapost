#!/usr/bin/env python3
"""Merkel 6p LOH test, step 3: per germline-heterozygous SNV, allele fractions in PBMC immune cells vs tumour
cells; SNVs annotated with gene and region. If the B*35:01/C*04:01 loss were a genomic deletion/LOH of the
HLA-B/C segment, expressed heterozygous SNVs in neighbouring non-HLA genes (MICA, MICB, DDX39B, BAG6, TNF,
...) would become mono-allelic in tumour cells; transcriptional silencing leaves them balanced.
Output (results/MCC/chr6_lohtest): snv_table.tsv, region_summary.tsv, near_BC_genes.tsv, fig_6p_loh.png/pdf"""
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import binomtest, fisher_exact  # noqa: E402

O = Path(os.environ.get("LOH_DIR", "/data/lab/data/research/sc_benchmark/results/MCC/chr6_lohtest"))
rows = []
for l in open(O / "ad_pbmc_tumour.tsv"):
    f = l.rstrip("\t\n").split("\t")
    pos, ref, alt = int(f[0]), f[1], f[2]
    p = [int(x) for x in f[3].split(",")[:2]]; t = [int(x) for x in f[4].split(",")[:2]]
    rows.append(dict(pos=pos, ref=ref, alt=alt, pbmc_ref=p[0], pbmc_alt=p[1], tum_ref=t[0], tum_alt=t[1]))
d = pd.DataFrame(rows)
genes = []
for l in open("/data/reference/star/grch38.gff3"):
    f = l.split("\t")
    if len(f) > 8 and f[0] == "6" and f[2] == "gene" and "biotype=protein_coding" in f[8]:
        name = f[8].split("Name=")[1].split(";")[0]
        s, e = int(f[3]), int(f[4])
        if name == "HLA-B":
            s, e = 31353872, 31357188          # GFF entry spans a read-through; use the HLA-B gene body
        genes.append((name, s, e))
def gene_of(p):
    hits = [g for g, s, e in genes if s <= p <= e]
    return ",".join(sorted(set(hits))) if hits else ""
d["gene"] = d.pos.map(gene_of)
CLASS_I = {"HLA-A", "HLA-B", "HLA-C"}
HLA_ALL = {g for g, _, _ in genes if g.startswith("HLA-")}
def region(r):
    gs = set(r.gene.split(",")) - {""}
    if gs & CLASS_I: return "HLA-A/B/C genes"
    if gs & HLA_ALL: return "other HLA genes"
    if 30_300_000 <= r.pos <= 32_300_000: return "non-HLA genes within 1 Mb of HLA-B/C"
    if 28_510_120 <= r.pos <= 33_480_577: return "rest of MHC"
    if r.pos < 59_800_000: return "6p outside MHC"
    return "6q"
d["region"] = d.apply(region, axis=1)
d["n_pbmc"] = d.pbmc_ref + d.pbmc_alt; d["n_tum"] = d.tum_ref + d.tum_alt
d = d[(d.n_pbmc >= 20) & (d.n_tum >= 10)].copy()
d["af_pbmc"] = d.pbmc_alt / d.n_pbmc; d["af_tum"] = d.tum_alt / d.n_tum
d["mono_tum"] = (d.af_tum <= 0.1) | (d.af_tum >= 0.9)
d["p_shift"] = [fisher_exact([[r.pbmc_ref, r.pbmc_alt], [r.tum_ref, r.tum_alt]])[1] for r in d.itertuples()]
d.to_csv(O / "snv_table.tsv", sep="\t", index=False)
order = ["HLA-A/B/C genes", "other HLA genes", "non-HLA genes within 1 Mb of HLA-B/C", "rest of MHC", "6p outside MHC", "6q"]
summ = d.groupby("region").agg(snvs=("pos", "size"), genes=("gene", lambda x: len(set(",".join(x).split(",")) - {""})),
                               median_minorAF_pbmc=("af_pbmc", lambda x: np.median(np.minimum(x, 1 - x))),
                               median_minorAF_tumour=("af_tum", lambda x: np.median(np.minimum(x, 1 - x))),
                               frac_monoallelic_tumour=("mono_tum", "mean"),
                               frac_shift_p01=("p_shift", lambda x: (x < 0.01).mean())).reindex(order)
summ.to_csv(O / "region_summary.tsv", sep="\t")
print(summ.round(3).to_string())
near = d[d.region.isin(["non-HLA genes within 1 Mb of HLA-B/C", "HLA-A/B/C genes"])].groupby(["region", "gene"]).agg(
    snvs=("pos", "size"), pbmc_alt_frac=("af_pbmc", "median"), tumour_alt_frac=("af_tum", "median"), tumour_reads=("n_tum", "sum"),
    monoallelic_snvs=("mono_tum", "sum")).reset_index().sort_values(["region", "gene"])
near.to_csv(O / "near_BC_genes.tsv", sep="\t", index=False)
print(near.round(3).to_string(index=False))
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
fig, axes = plt.subplots(2, 1, figsize=(9, 5), sharex=True, gridspec_kw={"height_ratios": [1, 1]})
col = {"HLA-A/B/C genes": "#eb6834", "other HLA genes": "#9b59b6", "non-HLA genes within 1 Mb of HLA-B/C": "#2a78d6",
       "rest of MHC": "#7fb2ea", "6p outside MHC": "#7a7974", "6q": "#c4c3be"}
for ax, (c, lab) in zip(axes, [("af_pbmc", "PBMC immune cells"), ("af_tum", "tumour cells")]):
    for reg in order:
        s = d[d.region == reg]
        ax.scatter(s.pos / 1e6, s[c], s=8, color=col[reg], label=reg if ax is axes[0] else None, alpha=0.8)
    ax.axvspan(31.26, 31.36, color="#eb6834", alpha=0.12); ax.set_ylim(-0.02, 1.02); ax.set_ylabel(f"ALT allele fraction\n{lab}")
axes[1].set_xlabel("chromosome 6 position (Mb)"); fig.legend(fontsize=7, frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.5, 0.0))
axes[0].set_title("Germline heterozygous SNVs (called in PBMC): allele balance in PBMC vs tumour cells (shaded: HLA-C/HLA-B)", fontsize=8.5, pad=8)
fig.tight_layout()
for e in ("png", "pdf"):
    fig.savefig(O / f"fig_6p_loh.{e}", dpi=300, bbox_inches="tight")
