#!/usr/bin/env python3
"""Single-cell dev summary for the report: accuracy (G-group) vs number of cells, per sample and method
(UMI-deduplicated reads; 2 random draws per cell number pooled). Writes CSV + figure into <out>."""
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

S = Path("/data/lab/data/research/sc_benchmark")
out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
MAP = {"NA18502": "NA18502", "NA12891_rep1": "NA12878", "NA12891_rep2": "NA12878", "NA12878": "NA12878"}
avail = [f"{s}:{i}" for s, i in MAP.items() if (S / "results" / s / "runs").exists()]
subprocess.run([sys.executable, str(S / "scripts/sc_score.py")] + avail, check=True, capture_output=True)
d = pd.read_csv(S / "results/sc_scores.tsv", sep="\t")
d = d[d.condition.str.endswith("_umi")]
d["cellset"] = d.condition.str.replace("_umi", "").str.replace(r"_s\d$", "", regex=True)
LAB = {"NA18502": "GSE126321 GM18502 (NA18502)", "NA12891_rep1": "GSE111912 rep1 (genotype = NA12878; labelled GM12891)",
       "NA12891_rep2": "GSE111912 rep2 (genotype = NA12878; labelled GM12891)", "NA12878": "GSE126321 GM12878 (NA12878)"}
TOOLS = [("hlapost_v8", "hlapost v8"), ("hlapost_imp", "hlapost v7 + imputation"), ("hlapost", "hlapost v7"), ("optitype", "OptiType"), ("arcashla", "arcasHLA")]
g = d.groupby(["sample", "cells", "tool"]).agg(correct=("score_g", "sum"), n=("score_g", "size")).reset_index()
g["accuracy"] = g.correct / (2 * g.n)
g["sample_label"] = g["sample"].map(LAB)
g.sort_values(["sample", "tool", "cells"]).to_csv(out / "sc_dev_accuracy_vs_cells.csv", index=False, encoding="utf-8-sig")
samples = sorted(g["sample"].unique())
fig, axes = plt.subplots(1, len(samples), figsize=(3.6 * len(samples), 3.2), sharey=True, squeeze=False)
COL = {"hlapost_v8": "#2a78d6", "hlapost_imp": "#7fb2ea", "hlapost": "#b9d3f2", "optitype": "#eb6834", "arcashla": "#1baf7a"}
plt.rcParams.update({"font.size": 9})
for ax, s in zip(axes[0], samples):
    for t, lab in TOOLS:
        x = g[(g["sample"] == s) & (g.tool == t)].sort_values("cells")
        if len(x):
            ax.plot(x.cells, x.accuracy, "o-", color=COL[t], label=lab, lw=2 if t in ("hlapost_v8", "optitype") else 1)
    ax.set_xscale("log"); ax.set_ylim(0, 1.03); ax.set_xlabel("cells"); ax.set_title(LAB[s], fontsize=7.5)
    ax.spines[["top", "right"]].set_visible(False); ax.grid(color="#e4e3df")
axes[0][0].set_ylabel("allele accuracy (G-group)"); axes[0][-1].legend(fontsize=7, frameon=False, loc="lower right")
fig.suptitle("Single-cell development set (10x 3'): accuracy vs number of cells", fontsize=9)
fig.tight_layout()
for e in ("png", "pdf"):
    fig.savefig(out / f"fig_sc_dev_accuracy_vs_cells.{e}", dpi=300, bbox_inches="tight")
print(g.pivot_table(index=["sample", "cells"], columns="tool", values="accuracy").round(2))
