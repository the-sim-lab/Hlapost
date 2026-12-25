#!/usr/bin/env python3
"""Summarise the known-beta mixtures: hlapost-beta (posterior median, 95% CrI) and the naive estimator
(reads strictly preferring one allele) against the true beta. Writes results/beta_sim/summary/*."""
import csv
import json
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

O = Path("/data/lab/data/research/bulk_graph_benchmark/results/beta_sim")
S = O / "summary"
S.mkdir(exist_ok=True)
rows = []
for m in csv.DictReader(open(O / "manifest.tsv"), delimiter="\t"):
    d = O / "runs" / m["mix"] / m["cond"]
    l = m["locus"]
    rec = dict(m, beta_true=float(m["beta_true"]), depth=int(m["depth"]), beta_target=float(m["beta_target"]))
    try:
        g = json.load(open(d / "given.json"))[l]["beta"]
        assert g["allele_a"] == m["allele_a"]
        rec.update(est=g["beta_median"], lo=g["ci95"][0], hi=g["ci95"][1], naive=g["naive_beta"],
                   informative=g["informative_reads"], p_extreme=g["p_beta_below_0p2_or_above_0p8"])
    except Exception:
        rec.update(est=np.nan, lo=np.nan, hi=np.nan, naive=np.nan, informative=0, p_extreme=np.nan)
    try:
        c = json.load(open(d / "called.json"))[l]
        rec["called_het"] = bool(c["heterozygous"])
        rec["called_correct_pair"] = sorted(c["call_allele"]) == sorted([m["allele_a"], m["allele_b"]])
    except Exception:
        rec["called_het"] = rec["called_correct_pair"] = False
    rows.append(rec)
with open(S / "per_mixture.tsv", "w") as fh:
    keys = ["mix", "locus", "depth", "beta_target", "seed", "beta_true", "est", "lo", "hi", "naive", "informative",
            "p_extreme", "called_het", "called_correct_pair"]
    fh.write("\t".join(keys) + "\n")
    for r in rows:
        fh.write("\t".join(str(r[k]) for k in keys) + "\n")
grp = defaultdict(list)
for r in rows:
    grp[(r["depth"], r["beta_target"])].append(r)
lines = ["depth\tbeta_target\tn\tmean_true\tbias_hlapost\tMAE_hlapost\tMAE_naive\tcoverage95_hlapost\tmedian_CI_width\t"
         "naive_undefined\tmedian_informative_reads\tcalled_het_frac\tcalled_correct_pair_frac"]
for (N, bt), rs in sorted(grp.items()):
    t = np.array([r["beta_true"] for r in rs]); e = np.array([r["est"] for r in rs]); nv = np.array([r["naive"] if r["naive"] is not None else np.nan for r in rs], float)
    lo = np.array([r["lo"] for r in rs]); hi = np.array([r["hi"] for r in rs])
    ok = ~np.isnan(e)
    lines.append("\t".join(map(str, [N, bt, len(rs), f"{t.mean():.3f}", f"{np.nanmean(e - t):+.4f}", f"{np.nanmean(abs(e - t)):.4f}",
                                     f"{np.nanmean(abs(nv - t)):.4f}", f"{np.mean((lo[ok] <= t[ok]) & (t[ok] <= hi[ok])):.3f}",
                                     f"{np.nanmedian(hi - lo):.3f}", int(np.isnan(nv).sum()),
                                     int(np.median([r['informative'] for r in rs])),
                                     f"{np.mean([r['called_het'] for r in rs]):.3f}", f"{np.mean([r['called_correct_pair'] for r in rs]):.3f}"])))
(S / "summary_by_depth_beta.tsv").write_text("\n".join(lines) + "\n")
print("\n".join(lines))

# figures
COL = {200: "#eb6834", 1000: "#1baf7a", 5000: "#2a78d6", 20000: "#0b0b0b"}
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#e4e3df"})
depths = sorted({r["depth"] for r in rows})
fig, axes = plt.subplots(1, len(depths), figsize=(3.0 * len(depths), 3.1), sharey=True)
for ax, N in zip(axes, depths):
    rs = [r for r in rows if r["depth"] == N and not np.isnan(r["est"])]
    t = np.array([r["beta_true"] for r in rs]); e = np.array([r["est"] for r in rs])
    lo = np.array([r["lo"] for r in rs]); hi = np.array([r["hi"] for r in rs])
    ax.errorbar(t, e, yerr=[e - lo, hi - e], fmt="o", ms=2.5, color=COL[N], ecolor=COL[N], alpha=0.35, elinewidth=0.6)
    ax.plot([0, 0.55], [0, 0.55], color="#52514e", lw=0.8, ls="--")
    cov = np.mean((lo <= t) & (t <= hi))
    ax.set_title(f"{N} HLA read pairs\n95% CrI coverage {cov:.0%}", fontsize=9)
    ax.set_xlabel("true β (minor allele share)")
    ax.set_xlim(0, 0.55); ax.set_ylim(0, 0.75)
axes[0].set_ylabel("estimated β (posterior median, 95% CrI)")
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(S / f"fig_beta_true_vs_est.{ext}", dpi=300, bbox_inches="tight")
plt.close(fig)
fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0))
bts = sorted({r["beta_target"] for r in rows})
for N in depths:
    mae_h = [np.nanmean([abs(r["est"] - r["beta_true"]) for r in grp[(N, b)]]) for b in bts]
    mae_n = [np.nanmean([abs((r["naive"] if r["naive"] is not None else np.nan) - r["beta_true"]) for r in grp[(N, b)]]) for b in bts]
    axes[0].plot(bts, mae_h, "o-", color=COL[N], label=f"hlapost, {N}")
    axes[0].plot(bts, mae_n, "s:", color=COL[N], alpha=0.7)
    cov = [np.mean([(r["lo"] <= r["beta_true"] <= r["hi"]) for r in grp[(N, b)] if not np.isnan(r["est"])]) for b in bts]
    axes[1].plot(bts, cov, "o-", color=COL[N], label=f"{N} pairs")
axes[0].set_xlabel("target β"); axes[0].set_ylabel("mean |error|  (solid: hlapost, dotted: naive)")
axes[1].axhline(0.95, color="#52514e", ls="--", lw=0.8); axes[1].set_ylim(0.5, 1.02)
axes[1].set_xlabel("target β"); axes[1].set_ylabel("95% CrI coverage")
axes[0].legend(fontsize=7, frameon=False); axes[1].legend(fontsize=7, frameon=False)
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(S / f"fig_beta_error_coverage.{ext}", dpi=300, bbox_inches="tight")
