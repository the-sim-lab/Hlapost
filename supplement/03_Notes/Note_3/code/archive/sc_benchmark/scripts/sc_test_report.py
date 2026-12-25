#!/usr/bin/env python3
"""Single-cell TEST set report: per-individual accuracy (G-group; draws pooled within individual) vs cells,
cluster bootstrap 95% CI over individuals, paired Wilcoxon hlapost vs OptiType with Holm correction.
Usage: sc_test_report.py <scores.tsv> <out_dir> <label>"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

scores, out, label = sys.argv[1], Path(sys.argv[2]), sys.argv[3]
out.mkdir(parents=True, exist_ok=True)
d = pd.read_csv(scores, sep="\t")
d = d[d.condition.str.endswith("_umi")]
d["cellset"] = d.condition.str.replace("_umi", "").str.replace(r"_s\d$", "", regex=True)
d["ncell"] = d.cellset.map(lambda c: 10**9 if c == "all" else int(c[1:]))
per = d.groupby(["sample", "ncell", "tool"]).score_g.mean().div(2).rename("acc").reset_index()
med_cells = d[d.cellset == "all"].groupby("sample").cells.first().median()
rng = np.random.default_rng(20261019)
TOOLS = [("hlapost_v10", "hlapost v10"), ("hlapost_imp", "hlapost"), ("hlapost_v8", "hlapost v8"), ("optitype", "OptiType"), ("arcashla", "arcasHLA")]
MAIN = __import__("os").environ.get("MAIN_TOOL", "hlapost_imp")
rows, pr = [], []
for n in sorted(per.ncell.unique()):
    w = per[per.ncell == n].pivot(index="sample", columns="tool", values="acc")
    for t, lab in TOOLS:
        if t not in w:
            continue
        v = w[t].dropna().values
        bs = [rng.choice(v, len(v)).mean() for _ in range(4000)]
        rows.append(dict(cells="all" if n == 10**9 else n, tool=lab, n_individuals=len(v), accuracy=v.mean(), ci_lo=np.percentile(bs, 2.5), ci_hi=np.percentile(bs, 97.5)))
    x = w[[MAIN, "optitype"]].dropna()
    diff = (x[MAIN] - x.optitype).values
    bs = [rng.choice(diff, len(diff)).mean() for _ in range(4000)]
    p = stats.wilcoxon(diff, zero_method="pratt").pvalue if np.any(diff) else 1.0
    pr.append(dict(cells="all" if n == 10**9 else n, n=len(diff), diff_pp=100 * diff.mean(), ci_lo_pp=100 * np.percentile(bs, 2.5), ci_hi_pp=100 * np.percentile(bs, 97.5),
                   better=(diff > 0).sum(), tie=(diff == 0).sum(), worse=(diff < 0).sum(), wilcoxon_p=p))
pr = pd.DataFrame(pr)
o = np.argsort(pr.wilcoxon_p.values); adj = np.empty(len(o)); run = 0
for i, j in enumerate(o):
    run = max(run, min(1, (len(o) - i) * pr.wilcoxon_p.values[j])); adj[j] = run
pr["holm_p"] = adj
acc = pd.DataFrame(rows)
acc.to_csv(out / "accuracy_vs_cells.csv", index=False, encoding="utf-8-sig")
pr.to_csv(out / "paired_hlapost_vs_optitype.csv", index=False, encoding="utf-8-sig")
COL = {"hlapost v10": "#0b3d91", "hlapost": "#2a78d6", "hlapost v8": "#9cc3ee", "OptiType": "#eb6834", "arcasHLA": "#1baf7a"}
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
fig, axes = plt.subplots(1, 2, figsize=(9, 3.3), gridspec_kw={"width_ratios": [1.3, 1]})
ax = axes[0]
xs = {c: (c if c != "all" else med_cells * 1.6) for c in acc.cells.unique()}
for t, lab in TOOLS:
    s = acc[acc.tool == lab]
    x = [xs[c] for c in s.cells]
    ax.plot(x, s.accuracy, "o-", color=COL[lab], label=lab, lw=2 if lab in ("hlapost v10", "hlapost", "OptiType") else 1)
    ax.fill_between(x, s.ci_lo, s.ci_hi, color=COL[lab], alpha=0.15, lw=0)
ax.set_xscale("log"); ticks = sorted(xs.values()); ax.set_xticks(ticks, [str(int(t)) if t < med_cells else f"all\n(~{int(med_cells)})" for t in ticks])
ax.set_ylim(0, 1.02); ax.set_xlabel("cells per individual"); ax.set_ylabel("allele accuracy (G-group)"); ax.legend(frameon=False, fontsize=7.5)
ax.set_title(f"{label}: n = {per['sample'].nunique()} individuals (95% bootstrap CI)", fontsize=8.5); ax.grid(color="#e4e3df")
ax = axes[1]
y = np.arange(len(pr))[::-1]
ax.errorbar(pr.diff_pp, y, xerr=[pr.diff_pp - pr.ci_lo_pp, pr.ci_hi_pp - pr.diff_pp], fmt="o", color="#2a78d6", capsize=3)
ax.axvline(0, color="black", lw=0.8)
for yi, (_, r) in zip(y, pr.iterrows()):
    ax.text(r.ci_hi_pp + 1, yi, "***" if r.holm_p < 0.001 else "**" if r.holm_p < 0.01 else "*" if r.holm_p < 0.05 else "n.s.", va="center", fontsize=7.5)
ax.set_yticks(y, [str(c) for c in pr.cells]); ax.set_ylabel("cells"); ax.set_xlabel(f"{dict(TOOLS)[MAIN]} − OptiType (pct. points)")
ax.set_title("paired difference (Wilcoxon, Holm)", fontsize=8.5)
fig.tight_layout()
for e in ("png", "pdf"):
    fig.savefig(out / f"fig_{label.split()[0]}_accuracy_vs_cells.{e}", dpi=300, bbox_inches="tight")
print(acc.pivot(index="cells", columns="tool", values="accuracy").round(3)); print(pr.round(4))
