#!/usr/bin/env python3
"""beta simulation (1440 mixtures): hlapost vs naive read counting vs arcasHLA quant (re-written 2026-10-27 from
per_mixture_with_arcas.tsv; the original script was not kept). Writes beta_tool_comparison.csv,
beta_error_within_threshold.csv and fig_beta_tool_comparison.{pdf,png} (PDF text editable: TrueType fonts).
Usage: beta_tool_comparison.py <per_mixture_with_arcas.tsv> <out_dir>"""
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none"})
import matplotlib.pyplot as plt
import numpy as np

src, out = Path(sys.argv[1]), Path(sys.argv[2])
rows = [r for r in csv.DictReader(open(src), delimiter="\t") if r["est"] != "nan"]
DEPTHS = sorted({int(r["depth"]) for r in rows})
f = lambda r, k: float(r[k]) if r[k] not in ("", "nan", "None") else np.nan

comp, thr = [], []
for d in DEPTHS:
    s = [r for r in rows if int(r["depth"]) == d]
    eh, en, ea = (np.array([f(r, k) for r in s]) for k in ("err_h", "err_n", "err_a"))
    cov = np.mean([f(r, "lo") <= f(r, "beta_true") <= f(r, "hi") for r in s])
    comp.append(dict(depth=d, n=len(s), MAE_hlapost=np.nanmean(eh), MAE_naive=np.nanmean(en), MAE_arcasHLA=np.nanmean(ea),
                     arcas_missing=int(np.isnan(ea).sum()), within005_hlapost=np.mean(eh <= 0.05),
                     within005_arcas=np.nanmean(ea <= 0.05), coverage95_hlapost=cov))
    thr.append({"HLA read pairs": d, "n": len(s), **{f"|error| <= {t}": f"{100 * np.mean(eh <= t):.1f}%" for t in (0.01, 0.02, 0.05, 0.1)}})
for name, data in [("beta_tool_comparison.csv", comp), ("beta_error_within_threshold.csv", thr)]:
    with open(out / name, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(data[0]))
        w.writeheader(); w.writerows(data)
for c in comp:
    print(f"{c['depth']:>6}  MAE hlapost {c['MAE_hlapost']:.4f}  naive {c['MAE_naive']:.4f}  arcasHLA {c['MAE_arcasHLA']:.4f}  coverage {c['coverage95_hlapost']:.3f}")

# ---- figure -------------------------------------------------------------------------------------------------------
BLUE, GREY, GREEN, ORANGE, INK = "#2a78d6", "#7a7a73", "#1baf7a", "#eb6834", "#1f1f1d"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#8a8a85", "axes.labelcolor": INK})
fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 3.6))
x = np.arange(len(DEPTHS)); w = 0.27
for i, (k, lab, col) in enumerate([("MAE_hlapost", "hlapost (posterior median)", BLUE), ("MAE_naive", "naive read counting", GREY),
                                   ("MAE_arcasHLA", "arcasHLA quant", GREEN)]):
    a1.bar(x + (i - 1) * w, [c[k] for c in comp], w, color=col, label=lab, linewidth=0)
a1.set_xticks(x, [str(d) for d in DEPTHS]); a1.set_xlabel("HLA read pairs"); a1.set_ylabel("mean |estimate − true β|")
a1.set_title(f"Error vs known β ({len(rows)} mixtures)", fontsize=10, color=INK); a1.legend(frameon=False)
cols = dict(zip(DEPTHS, [ORANGE, GREEN, BLUE, INK]))
for d in DEPTHS:
    s = [r for r in rows if int(r["depth"]) == d]
    a2.scatter([f(r, "beta_true") for r in s], [f(r, "arcas") for r in s], s=9, alpha=0.45, color=cols[d], label=f"{d} pairs", linewidths=0)
a2.plot([0, 0.55], [0, 0.55], "--", color="#555", lw=1)
a2.set_xlabel("true β"); a2.set_ylabel("arcasHLA quant β"); a2.legend(frameon=False, loc="upper left")
a2.set_title("arcasHLA quant on the same mixtures", fontsize=10, color=INK)
for ax in (a1, a2):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(out / f"fig_beta_tool_comparison.{ext}", dpi=300, bbox_inches="tight")
