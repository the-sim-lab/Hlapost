#!/usr/bin/env python3
"""STEP 5-6 of the large-scale frozen holdout evaluation: scoring + statistics + paper-ready tables.
Reads finished runs only (never re-genotypes). Unit of statistical analysis = sample (one run per individual);
the three loci and the two subsampling seeds of a sample are pooled inside that sample.

Usage (large holdout, default paths):
  analyze_frozen_large.py
Usage (same analysis on another frozen-v6 set, e.g. test-C, for checking):
  analyze_frozen_large.py --truth truth/testC_24_samples.tsv --runs results/testC/runs \
      --hlapost results/testC/hlapost_frozen_v6 --out results/testC/frozen_v6_analysis
Layouts: <runs>/<tag>/<cond>/{optitype,arcashla,hlapost}/ ; --hlapost overrides the hlapost location as
<hlapost>/<tag>/<cond>/result.json (+ time.txt).

Outputs in --out: predictions_all.tsv, accuracy_by_depth.tsv, accuracy_by_read_length.tsv,
paired_hlapost_vs_optitype.tsv, mcnemar_full_depth.tsv, calibration.tsv, runtime_memory.tsv,
failure_cases.tsv, FINAL_summary.txt
"""
import argparse
import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path("/data/lab/data/research/bulk_graph_benchmark")
sys.path.insert(0, str(ROOT / "scripts"))
from score_validation24 import parse_truth, locus_score, arcas_calls, optitype_calls, m as match2  # noqa: E402

NOM_G = Path("/data/lab/data/research/repos/arcashla/dat/IMGTHLA/wmda/hla_nom_g.txt")
_G = None


def g_groups(two):
    """2-field allele -> set of IMGT G groups of its members (alleles in no G group: their own 2-field)."""
    global _G
    if _G is None:
        _G = defaultdict(set)
        for line in open(NOM_G):
            if line.startswith("#"):
                continue
            loc, als, grp = line.strip().split(";")
            for a in als.split("/"):
                t = loc + ":".join(a.split(":")[:2])
                _G[t].add(loc + grp if grp else t)
    return _G.get(two, {two})


def locus_score_g(calls, haps):
    """--resolution g: a called allele matches a truth position if it is one of the accepted 2-field
    alternatives OR shares an IMGT G group (identical exons 2+3) with one of them. Used because the
    truth typing (1000 Genomes PCR-SBT) only sequenced exons 2 and 3 of class I."""
    if not calls:
        return None
    def mg(c, hap):
        return match2(c, hap) or any(g_groups(c) & g_groups(t) for t in hap if ":" in t)
    c1, c2 = (calls * 2)[:2]
    h1, h2 = haps
    return max(mg(c1, h1) + mg(c2, h2), mg(c1, h2) + mg(c2, h1))

LOCI = ["A", "B", "C"]
TOOLS = ["hlapost", "optitype", "arcashla"]
B = 4000
RNG = np.random.default_rng(20261012)


def level_of(c):
    return 10**9 if c == "full" else int(c.split("_")[0][1:])


def lname(l):
    return "full" if l == 10**9 else str(l)


def read_time(d):
    try:
        w, m = (d / "time.txt").read_text().split()[-2:]
        return float(w), int(m) / 1024
    except (OSError, ValueError):
        return np.nan, np.nan


def exit_codes(runs_root):
    ex = {}
    files = list(runs_root.parent.glob("status/task_status_*.txt")) + list(runs_root.parent.glob("task_status*.txt")) \
        + list(runs_root.parent.glob("*/status.txt"))
    for f in sorted(files, key=lambda f: ("rerun" in f.name, str(f))):      # reruns override the original attempt
        for line in open(f):
            p = line.split()
            if len(p) >= 4 and p[3].startswith("exit="):
                ex[(p[0], p[1], p[2])] = p[3][5:]
            elif len(p) >= 3 and p[2].startswith("exit="):        # hlapost status: tag cond exit=
                ex[(p[0], p[1], "hlapost")] = p[2][5:]
    return ex


def collect(args):
    truth_rows = list(csv.DictReader(open(args.truth), delimiter="\t"))
    runs = Path(args.runs)
    ex = exit_codes(runs)
    preds, fails = [], []
    for t in truth_rows:
        s = t["sample_id"]
        tag = s.replace(":", "_")
        rl = "37bp" if t["read_length"] in ("37", "38") else "75/76bp"
        truth = {l: parse_truth(t[f"HLA-{l}_truth"]) for l in LOCI}
        sdir = runs / tag
        conds = sorted({p.name for p in sdir.glob("*")}) if sdir.exists() else []
        if args.hlapost:
            hp = Path(args.hlapost) / tag
            conds = sorted(set(conds) | ({p.name for p in hp.glob("*")} if hp.exists() else set()))
        if not conds:
            fails.append(dict(sample=s, cond="-", tool="-", locus="-", category="NOT_RUN", detail="no outputs (prep failed?)"))
            continue
        for cond in conds:
            for tool in TOOLS:
                if tool == "hlapost":
                    d = (Path(args.hlapost) / tag / cond) if args.hlapost else (sdir / cond / "hlapost")
                    res = json.load(open(d / "result.json")) if (d / "result.json").exists() else None
                    calls = {l: res[l]["call"] for l in LOCI if res and res.get(l)} if res else None
                else:
                    d = sdir / cond / tool
                    res = None
                    calls = (arcas_calls if tool == "arcashla" else optitype_calls)(sdir / cond) if d.exists() else None
                wall, rss = read_time(d)
                code = ex.get((tag, cond, tool), "NA")
                if calls is None:
                    fails.append(dict(sample=s, cond=cond, tool=tool, locus="all", category="NO_OUTPUT",
                                      detail=f"exit={code}"))
                for l in LOCI:
                    call = (calls or {}).get(l) or []
                    sc = (locus_score_g if args.resolution == "g" else locus_score)(call, truth[l]) if call else None
                    r = dict(sample=s, individual=s.split(":")[-1], read_length=t["read_length"], rl_group=rl, cond=cond,
                             level=level_of(cond), seed=cond.split("_s")[-1] if cond != "full" else "-", tool=tool, locus=l,
                             call=" + ".join(call) if call else "NO_CALL", truth=t[f"HLA-{l}_truth"], score=sc or 0,
                             nocall=sc is None, exit=code, wall_s=wall, peak_rss_mb=rss,
                             posterior=np.nan, top_alternatives="", allele_marginals="", rare_added="", hla_read_pairs="")
                    if tool == "hlapost" and res and res.get(l):
                        h = res[l]
                        r["posterior"] = h["posterior"]
                        r["top_alternatives"] = json.dumps([[" + ".join(x["genotype"]), round(x["posterior"], 4)] for x in h["top"][1:5]])
                        r["allele_marginals"] = json.dumps({k: round(v, 4) for k, v in h["allele_presence"].items()})
                        r["rare_added"] = json.dumps([a for a, _ in res.get("expansion", {}).get(l, {}).get("added", [])])
                        r["hla_read_pairs"] = h["n_reads"]
                    if calls is not None and sc is None:
                        fails.append(dict(sample=s, cond=cond, tool=tool, locus=l, category="NO_CALL_AT_LOCUS", detail=f"exit={code}"))
                    preds.append(r)
    return preds, fails


def per_sample(preds, tool, level, grp):
    d = defaultdict(lambda: [0, 0])
    for r in preds:
        if r["tool"] == tool and r["level"] == level and (grp == "all" or r["rl_group"] == grp):
            d[r["sample"]][0] += r["score"]
            d[r["sample"]][1] += 2
    return d


def boot(c, n):
    idx = RNG.integers(0, len(c), (B, len(c)))
    bs = c[idx].sum(1) / n[idx].sum(1)
    return np.percentile(bs, 2.5), np.percentile(bs, 97.5)


def holm(ps):
    ps = np.asarray(ps, float)
    adj = np.empty_like(ps)
    run = 0.0
    for i, j in enumerate(np.argsort(ps)):
        run = max(run, min(1.0, (len(ps) - i) * ps[j]))
        adj[j] = run
    return adj


def write(path, rows, cols=None):
    cols = cols or list(rows[0])
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join("" if (isinstance(r[c], float) and np.isnan(r[c])) else
                               (f"{r[c]:.6g}" if isinstance(r[c], float) else str(r[c])) for c in cols) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--truth", default=str(ROOT / "truth/large_holdout_samples.tsv"))
    ap.add_argument("--runs", default=str(ROOT / "results/frozen_large/runs"))
    ap.add_argument("--hlapost", default="")
    ap.add_argument("--out", default=str(ROOT / "results/frozen_large"))
    ap.add_argument("--resolution", choices=["2field", "g"], default="2field",
                    help="2field (primary, as specified) or g (secondary: IMGT G-group / exons 2+3 level)")
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    preds, fails = collect(args)
    write(out / "predictions_all.tsv", preds)
    levels = sorted({r["level"] for r in preds}, reverse=True)
    groups = ["all"] + sorted({r["rl_group"] for r in preds})
    # A/B accuracy
    acc_rows = []
    for g in groups:
        for l in levels:
            for tool in TOOLS:
                d = per_sample(preds, tool, l, g)
                if not d:
                    continue
                c = np.array([v[0] for v in d.values()], float)
                n = np.array([v[1] for v in d.values()], float)
                lo, hi = boot(c, n)
                nloc = [r for r in preds if r["tool"] == tool and r["level"] == l and (g == "all" or r["rl_group"] == g)]
                acc_rows.append(dict(group=g, depth=lname(l), tool=tool, n_samples=len(d), allele_accuracy=c.sum() / n.sum(),
                                     ci95_lo=lo, ci95_hi=hi, locus_exact=np.mean([r["score"] == 2 for r in nloc]),
                                     no_call_loci=sum(r["nocall"] for r in nloc), n_locus_calls=len(nloc)))
    write(out / "accuracy_by_depth.tsv", [r for r in acc_rows if r["group"] == "all"])
    write(out / "accuracy_by_read_length.tsv", acc_rows)
    # C paired
    pr = []
    for g in groups:
        sub = []
        for l in levels:
            a, b = per_sample(preds, "hlapost", l, g), per_sample(preds, "optitype", l, g)
            s = sorted(set(a) & set(b))
            if not s:
                continue
            da = np.array([a[k][0] / a[k][1] for k in s])
            db = np.array([b[k][0] / b[k][1] for k in s])
            diff = da - db
            idx = RNG.integers(0, len(s), (B, len(s)))
            bs = diff[idx].mean(1)
            p = stats.wilcoxon(da, db, zero_method="pratt").pvalue if np.any(diff != 0) else 1.0
            sub.append(dict(group=g, depth=lname(l), n_samples=len(s), mean_diff_pp=100 * diff.mean(),
                            ci95_lo_pp=100 * np.percentile(bs, 2.5), ci95_hi_pp=100 * np.percentile(bs, 97.5),
                            samples_better=int((diff > 0).sum()), ties=int((diff == 0).sum()), samples_worse=int((diff < 0).sum()),
                            wilcoxon_p=p))
        for x, h in zip(sub, holm([x["wilcoxon_p"] for x in sub])):
            x["holm_p"] = h
        pr += sub
    write(out / "paired_hlapost_vs_optitype.tsv", pr)
    # D McNemar full depth
    mc = []
    for g in groups:
        key = lambda r: (r["sample"], r["locus"])  # noqa: E731
        A = {key(r): r["score"] == 2 for r in preds if r["tool"] == "hlapost" and r["level"] == 10**9 and (g == "all" or r["rl_group"] == g)}
        O = {key(r): r["score"] == 2 for r in preds if r["tool"] == "optitype" and r["level"] == 10**9 and (g == "all" or r["rl_group"] == g)}
        ks = set(A) & set(O)
        if not ks:
            continue
        both = sum(A[k] and O[k] for k in ks)
        h_only = sum(A[k] and not O[k] for k in ks)
        o_only = sum(O[k] and not A[k] for k in ks)
        none = sum(not A[k] and not O[k] for k in ks)
        p = stats.binomtest(h_only, h_only + o_only, 0.5).pvalue if h_only + o_only else 1.0
        mc.append(dict(group=g, n_loci=len(ks), both_correct=both, hlapost_only_correct=h_only, optitype_only_correct=o_only,
                       both_wrong=none, exact_mcnemar_p=p, note="locus-level; ignores within-sample clustering (supplementary)"))
    write(out / "mcnemar_full_depth.tsv", mc)
    # E calibration (all depths pooled, locus = exact genotype correct)
    hp = [r for r in preds if r["tool"] == "hlapost" and not np.isnan(r["posterior"])]
    p = np.array([r["posterior"] for r in hp])
    y = np.array([r["score"] == 2 for r in hp], float)
    cal = []
    edges = [0, 0.5, 0.7, 0.9, 0.95, 0.99, 1.0001]
    ece = 0.0
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (p >= lo) & (p < hi)
        if m.sum():
            ece += m.sum() / len(p) * abs(p[m].mean() - y[m].mean())
            cal.append(dict(kind="bin", lo=lo, hi=min(hi, 1.0), n_loci=int(m.sum()), mean_posterior=p[m].mean(), observed_exact=y[m].mean(), coverage=m.mean()))
    for t in (0.90, 0.95, 0.99):
        m = p >= t
        cal.append(dict(kind=f"posterior>={t}", lo=t, hi=1.0, n_loci=int(m.sum()), mean_posterior=p[m].mean() if m.any() else np.nan,
                        observed_exact=y[m].mean() if m.any() else np.nan, coverage=m.mean()))
    brier = float(np.mean((p - y) ** 2)) if len(p) else np.nan
    cal.append(dict(kind="ECE", lo=np.nan, hi=np.nan, n_loci=len(p), mean_posterior=ece, observed_exact=np.nan, coverage=np.nan))
    cal.append(dict(kind="Brier", lo=np.nan, hi=np.nan, n_loci=len(p), mean_posterior=brier, observed_exact=np.nan, coverage=np.nan))
    write(out / "calibration.tsv", cal)
    # F cost (one value per sample-run: locus A rows)
    cost = []
    for tool in TOOLS:
        for l in levels:
            w = np.array([r["wall_s"] for r in preds if r["tool"] == tool and r["level"] == l and r["locus"] == "A" and not np.isnan(r["wall_s"])])
            m = np.array([r["peak_rss_mb"] for r in preds if r["tool"] == tool and r["level"] == l and r["locus"] == "A" and not np.isnan(r["peak_rss_mb"])])
            if len(w):
                cost.append(dict(tool=tool, depth=lname(l), n_runs=len(w), wall_median_s=np.median(w), wall_q1_s=np.percentile(w, 25),
                                 wall_q3_s=np.percentile(w, 75), rss_median_mb=np.median(m), rss_q1_mb=np.percentile(m, 25),
                                 rss_q3_mb=np.percentile(m, 75)))
    write(out / "runtime_memory.tsv", cost)
    # failures: technical + no-calls + full-depth wrong calls (for error review)
    for r in preds:
        if r["level"] == 10**9 and not r["nocall"] and r["score"] < 2:
            fails.append(dict(sample=r["sample"], cond="full", tool=r["tool"], locus=r["locus"], category=f"WRONG_CALL_{r['score']}of2",
                              detail=f"call={r['call']} | truth={r['truth'][:80]}" + (f" | post={r['posterior']:.3f}" if r["tool"] == "hlapost" else "")))
    for f in sorted((Path(args.runs).parent / "status").glob("*.prep")) if (Path(args.runs).parent / "status").exists() else []:
        v = f.read_text().strip()
        if v != "ok":
            fails.append(dict(sample=f.stem, cond="-", tool="-", locus="-", category="PREP_FAILED", detail=v))
    write(out / "failure_cases.tsv", fails if fails else [dict(sample="", cond="", tool="", locus="", category="NONE", detail="")],
          ["sample", "cond", "tool", "locus", "category", "detail"])
    # summary
    L = [f"frozen hlapost v6 evaluation — truth {args.truth} — scoring resolution {args.resolution}", f"samples with any output: {len({r['sample'] for r in preds})}",
         f"read-length groups: {groups[1:]}", ""]
    L.append("allele accuracy (95% CI, bootstrap over samples)")
    for g in groups:
        for l in levels:
            cells = []
            for tool in TOOLS:
                x = [r for r in acc_rows if r["group"] == g and r["depth"] == lname(l) and r["tool"] == tool]
                if x:
                    x = x[0]
                    cells.append(f"{tool} {x['allele_accuracy']:.1%} [{x['ci95_lo']:.1%},{x['ci95_hi']:.1%}]")
            L.append(f"  {g:8s} {lname(l):>6s}  n={x['n_samples']:3d}  " + "  ".join(cells))
    L.append("\npaired hlapost - OptiType (pp, 95% CI, better/tie/worse, Holm p)")
    for x in pr:
        L.append(f"  {x['group']:8s} {x['depth']:>6s}  {x['mean_diff_pp']:+.1f} [{x['ci95_lo_pp']:+.1f},{x['ci95_hi_pp']:+.1f}]  "
                 f"{x['samples_better']}/{x['ties']}/{x['samples_worse']}  Holm p={x['holm_p']:.2g}")
    L.append("\nfull-depth McNemar: " + "; ".join(f"{m['group']}: hlapost-only {m['hlapost_only_correct']}, OptiType-only {m['optitype_only_correct']}, both wrong {m['both_wrong']}, p={m['exact_mcnemar_p']:.2g}" for m in mc))
    L.append(f"\ncalibration: ECE={ece:.3f} Brier={brier:.3f}; " + "; ".join(f"{c['kind']}: {c['observed_exact']:.1%} of {c['n_loci']} (coverage {c['coverage']:.1%})" for c in cal if c["kind"].startswith("posterior")))
    L.append("\ncost (median wall s / RSS MB): " + "; ".join(f"{c['tool']} {c['depth']}: {c['wall_median_s']:.1f}s/{c['rss_median_mb']:.0f}MB" for c in cost if c["depth"] in ("full", "1000", "100")))
    cats = defaultdict(int)
    for f in fails:
        cats[(f["tool"], f["category"])] += 1
    L.append("\nfailure / error cases: " + "; ".join(f"{k[0]} {k[1]}: {v}" for k, v in sorted(cats.items())))
    (out / "FINAL_summary.txt").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
