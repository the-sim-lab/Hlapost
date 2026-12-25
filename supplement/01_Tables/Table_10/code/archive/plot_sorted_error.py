#!/usr/bin/env python3
"""Per-mixture |estimated beta - true beta|, sorted ascending (left -> right), one panel per depth;
bar version and scatter version. Colour = true beta."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

S = Path("/data/lab/data/research/bulk_graph_benchmark/results/beta_sim/summary")
rows = [r for r in csv.DictReader(open(S / "per_mixture.tsv"), delimiter="\t") if r["est"] != "nan"]
depths = sorted({int(r["depth"]) for r in rows})
betas = sorted({float(r["beta_target"]) for r in rows})
cmap = plt.get_cmap("viridis")
col = {b: cmap(i / (len(betas) - 1)) for i, b in enumerate(betas)}
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
ymax = max(abs(float(r["est"]) - float(r["beta_true"])) for r in rows) * 1.05
for kind in ("bar", "scatter"):
    fig, axes = plt.subplots(1, len(depths), figsize=(3.3 * len(depths), 3.2), sharey=True)
    for ax, N in zip(axes, depths):
        rs = [r for r in rows if int(r["depth"]) == N]
        err = np.array([abs(float(r["est"]) - float(r["beta_true"])) for r in rs])
        bt = [float(r["beta_target"]) for r in rs]
        o = np.argsort(err)
        x = np.arange(1, len(o) + 1)
        c = [col[bt[i]] for i in o]
        if kind == "bar":
            ax.bar(x, err[o], width=1.0, color=c, linewidth=0)
        else:
            ax.scatter(x, err[o], s=6, c=c, linewidths=0)
        ax.axhline(np.median(err), color="#52514e", lw=0.8, ls="--")
        ax.set_title(f"{N} HLA read pairs\nmedian |error| {np.median(err):.3f}, 90th pct {np.percentile(err, 90):.3f}", fontsize=9)
        ax.set_xlabel(f"mixtures, sorted by |error| (n = {len(o)})")
        ax.set_xlim(0, len(o) + 1)
        ax.set_ylim(0, ymax)
        ax.grid(axis="y", color="#e4e3df")
    axes[0].set_ylabel("|estimated β − true β|")
    handles = [plt.Line2D([], [], marker="s", ls="", color=col[b], label=f"true β ≈ {b}") for b in betas]
    fig.legend(handles=handles, loc="upper center", ncol=len(betas), frameon=False, bbox_to_anchor=(0.5, 1.08), fontsize=8)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(S / f"fig_beta_sorted_error_{kind}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
