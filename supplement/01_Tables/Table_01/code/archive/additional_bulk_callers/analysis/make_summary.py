#!/usr/bin/env python3
"""All-tool summary after score_tools.py all: accuracy (G, 2-field) per tool x set x depth as wide tables, no-call
rates, runtime/memory medians, and paired comparison of every tool against hlapost (Wilcoxon over individuals, Holm
within set x depth). Writes analysis/summary_*.csv and analysis/SUMMARY.md.
Usage: make_summary.py"""
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import wilcoxon

A = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(A / "scores_long.tsv"), delimiter="\t"))
dep = lambda c: "full" if c == "full" else c.split("_")[0][1:]
DEPTHS = ["full", "20000", "5000", "2000", "1000", "500", "200", "100"]
NAMES = {"hlapost": "HLApost", "optitype": "OptiType", "arcashla": "arcasHLA", "t1k": "T1K", "seq2hla": "seq2HLA",
         "hisatgenotype": "HISAT-genotype", "hlavbseq": "HLA-VBSeq", "bwakit": "bwakit", "hlapers": "HLApers",
         "hlaminer": "HLAminer", "hlaforest": "HLAforest", "rna2hla": "RNA2HLA", "hlaprofiler": "HLAProfiler"}

ind = defaultdict(lambda: defaultdict(list))      # (tool,set,depth) -> sample -> [(g,2f,nocall)]
cost = defaultdict(list)
for r in rows:
    k = (r["tool"], r["set"], dep(r["cond"]))
    ind[k][r["sample"]].append((int(r["score_g"]) / 2, int(r["score_2f"]) / 2, r["call"] == "NO_CALL"))
    if r["locus"] == "A" and r["wall_s"] not in ("", "NA"):
        try:
            cost[k].append((float(r["wall_s"]), float(r["rss_mb"])))
        except ValueError:
            pass
acc = {}
for k, d in ind.items():
    per = {s: (np.mean([x[0] for x in v]), np.mean([x[1] for x in v])) for s, v in d.items()}
    nc = np.mean([x[2] for v in d.values() for x in v])
    acc[k] = (per, nc)

tools = sorted({k[0] for k in acc}, key=lambda t: list(NAMES).index(t) if t in NAMES else 99)
sets = ["geuvadis267", "mage196", "pooled"]


def per_ind(tool, s, d):
    if s == "pooled":
        out = {}
        for ss in ("geuvadis267", "mage196"):
            if (tool, ss, d) in acc:
                out.update({f"{ss}:{k}": v for k, v in acc[(tool, ss, d)][0].items()})
        return out
    return acc.get((tool, s, d), ({}, 0))[0]


wide, comp = [], []
for s in sets:
    for t in tools:
        row = {"set": s, "tool": NAMES.get(t, t)}
        for d in DEPTHS:
            p = per_ind(t, s, d)
            row[f"{d}_G"] = round(100 * np.mean([v[0] for v in p.values()]), 2) if p else ""
            row[f"{d}_n"] = len(p)
        wide.append(row)
    for d in DEPTHS:
        ref = per_ind("hlapost", s, d)
        block = []
        for t in tools:
            if t == "hlapost":
                continue
            p = per_ind(t, s, d)
            common = [k for k in ref if k in p]
            if not common:
                continue
            diff = np.array([ref[k][0] - p[k][0] for k in common])
            nz = diff[diff != 0]
            block.append(dict(set=s, depth=d, tool=NAMES.get(t, t), n=len(common), hlapost_minus_tool_pp=round(100 * diff.mean(), 2),
                              better=int((diff > 0).sum()), tie=int((diff == 0).sum()), worse=int((diff < 0).sum()),
                              p=wilcoxon(nz).pvalue if len(nz) else 1.0))
        ps = np.array([b["p"] for b in block]); order = np.argsort(ps); run = 0
        for i, j in enumerate(order):
            run = max(run, min(1.0, (len(ps) - i) * ps[j])); block[j]["p_holm"] = run
        comp += block
cost_rows = [dict(tool=NAMES.get(t, t), set=s, depth=d, n=len(v), wall_median_s=round(float(np.median([x[0] for x in v])), 1),
                  rss_median_mb=round(float(np.median([x[1] for x in v])), 0))
             for (t, s, d), v in sorted(cost.items()) if v]
nc_rows = [dict(tool=NAMES.get(t, t), set=s, depth=d, nocall_locus_frac=round(acc[(t, s, d)][1], 4)) for (t, s, d) in sorted(acc)]
for name, data in [("summary_accuracy_wide.csv", wide), ("summary_vs_hlapost.csv", comp), ("summary_runtime.csv", cost_rows),
                   ("summary_nocall.csv", nc_rows)]:
    with open(A / name, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(data[0])); w.writeheader(); w.writerows(data)

md = ["# All-tool benchmark summary", "", "G-group allele accuracy (%) per individual, averaged over loci and seeds. "
      "Bulk sets: GEUVADIS 267 (75/76 bp), MAGE 196 (150 bp), pooled 463.", ""]
for s in sets:
    md += [f"## {s}", "", "| tool | " + " | ".join(DEPTHS) + " |", "|---" * (len(DEPTHS) + 1) + "|"]
    for r in wide:
        if r["set"] == s:
            md.append(f"| {r['tool']} | " + " | ".join(str(r[f'{d}_G']) for d in DEPTHS) + " |")
    md.append("")
open(A / "SUMMARY.md", "w").write("\n".join(md))
print("\n".join(md))
