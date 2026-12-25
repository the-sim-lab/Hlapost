#!/usr/bin/env python3
"""All hlapost test results in one place: by data type (bulk / single cell), by read length, and an overview.
Reads only finished score tables (never re-genotypes). G-group allele accuracy; unit = individual (loci and the two
subsampling seeds averaged inside an individual); hlapost - OptiType paired Wilcoxon (zero differences dropped),
Holm within each table; individual-level bootstrap 95% CI for the difference.
MAGE: uses results/mage_test/final_g once it exists, otherwise prelim_g, where full-depth OptiType tasks killed by
memory (exit 137, technical retry pending) are left out of that one comparison and flagged.
Writes ../tables/*.csv and prints the markdown tables that RESULTS_TABLES.md is built from."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

R = Path("/data/lab/data/research")
BK = R / "bulk_graph_benchmark/results"
SC = R / "sc_benchmark/results"
OUT = Path(__file__).resolve().parents[1]
(OUT / "tables").mkdir(exist_ok=True)
TOOLS = ["hlapost", "optitype", "arcashla"]
rng = np.random.default_rng(20261026)

# ---- bulk -------------------------------------------------------------------------------------------------------
mage_dir = BK / "mage_test/final_g" if (BK / "mage_test/final_g/predictions_all.tsv").exists() else BK / "mage_test/prelim_g"
MAGE_FINAL = mage_dir.name == "final_g"
bulk = []
for ds, path, rl in [("GEUVADIS 267", BK / "frozen_large/analysis_g/predictions_all.tsv", "75/76 bp"),
                     ("MAGE 196", mage_dir / "predictions_all.tsv", "150 bp")]:
    p = pd.read_csv(path, sep="\t", dtype={"exit": str})
    p["pending"] = (p.tool == "optitype") & (p.cond == "full") & (p["exit"] == "137")
    p = p[~p.pending]
    p["depth"] = np.where(p.cond == "full", "full", p.level.astype(str))
    p["ds"], p["rl"], p["acc"] = ds, rl, p.score / 2
    bulk.append(p[["ds", "rl", "individual", "depth", "tool", "acc"]])
bulk = pd.concat(bulk)
BULK_DEPTHS = ["full", "20000", "5000", "2000", "1000", "500", "200", "100"]

# ---- single cell ------------------------------------------------------------------------------------------------
def sc_load(path, ds, rl, chem, hl_name, drop=()):
    d = pd.read_csv(path, sep="\t")
    d = d[~d.individual.isin(drop)].replace({hl_name: "hlapost"})
    d = d[d.tool.isin(TOOLS)]
    d["depth"] = d.condition.str.split("_").str[0].replace({"all": "all"})
    d["ds"], d["rl"], d["chem"], d["acc"] = ds, rl, chem, d.score_g / 2
    return d[["ds", "rl", "chem", "individual", "depth", "tool", "acc"]]

sc = pd.concat([
    sc_load(SC / "sc_scores_GSE205796.tsv", "GSE205796", "150 bp", "10x 3' v3.1", "hlapost_imp"),
    sc_load(SC / "gse120221_test/scores.tsv", "GSE120221", "98 bp", "10x 3' v2", "hlapost_f11", drop=("Q",)),
    sc_load(SC / "gse324622_test/scores.tsv", "GSE324622", "150 bp", "10x 3' v3.1", "hlapost_f11"),
    sc_load(SC / "minervina_test/scores.tsv", "Minervina", "90 bp", "10x 5'", "hlapost_imp"),
])
SC_DEPTHS = ["all", "c200", "c100", "c50", "c20", "c10"]


def summarize(d, depths, group_name):
    rows = []
    for dep in depths:
        g = d[d.depth == dep].groupby(["ds", "individual", "tool"]).acc.mean().unstack()
        if g.empty:
            continue
        r = {"group": group_name, "depth": dep, "n": len(g)}
        for t in TOOLS:
            r[t] = g[t].mean() if t in g else np.nan
        pair = g[["hlapost", "optitype"]].dropna()
        diff = (pair.hlapost - pair.optitype).values
        nz = diff[diff != 0]
        bs = [diff[rng.integers(0, len(diff), len(diff))].mean() for _ in range(2000)]
        r.update(n_pair=len(pair), diff=100 * diff.mean(), lo=100 * np.percentile(bs, 2.5), hi=100 * np.percentile(bs, 97.5),
                 better=int((diff > 0).sum()), tie=int((diff == 0).sum()), worse=int((diff < 0).sum()),
                 p=wilcoxon(nz).pvalue if len(nz) else 1.0)
        rows.append(r)
    return rows


def holm(df):
    p = df.p.values
    order = np.argsort(p)
    adj, run = np.empty(len(p)), 0.0
    for k, i in enumerate(order):
        run = max(run, min(1.0, (len(p) - k) * p[i]))
        adj[i] = run
    df["p_holm"] = adj
    return df


def table(rows, name):
    df = holm(pd.DataFrame(rows))
    df.to_csv(OUT / f"tables/{name}.csv", index=False)
    return df


bulk_rl = table(summarize(bulk[bulk.ds == "GEUVADIS 267"], BULK_DEPTHS, "75/76 bp (GEUVADIS 267)")
                + summarize(bulk[bulk.ds == "MAGE 196"], BULK_DEPTHS, "150 bp (MAGE 196)")
                + summarize(bulk, BULK_DEPTHS, "bulk pooled (463)"), "bulk_by_read_length")
sc_rl = table(summarize(sc[sc.ds == "Minervina"], SC_DEPTHS, "90 bp, 10x 5' (Minervina 19)")
              + summarize(sc[sc.ds == "GSE120221"], SC_DEPTHS, "98 bp, 10x 3' v2 (GSE120221 19)")
              + summarize(sc[sc.rl == "150 bp"], SC_DEPTHS, "150 bp, 10x 3' v3.1 (GSE205796+GSE324622 316)")
              + summarize(sc[sc.chem != "10x 5'"], SC_DEPTHS, "10x 3' pooled (335)")
              + summarize(sc, SC_DEPTHS, "single cell pooled (354)"), "sc_by_read_length")

# overview: every data set at its richest and its sparsest level, plus all individuals at the richest level
ov = []
for ds in ["GEUVADIS 267", "MAGE 196"]:
    ov += summarize(bulk[bulk.ds == ds], ["full", "100"], ds)
for ds in ["GSE205796", "GSE120221", "GSE324622", "Minervina"]:
    ov += summarize(sc[sc.ds == ds], ["all", "c10"], ds)
rich = pd.concat([bulk[bulk.depth == "full"].assign(depth="max"), sc[sc.depth == "all"].assign(depth="max")])
ov += summarize(rich, ["max"], "all 817 individuals, full depth / all cells")
overview = table(ov, "overview")


def fmt(df):
    lines = ["| 组 | 深度 | n | hlapost | OptiType | arcasHLA | 差值 [95% CI] | 好/平/差 | Holm p |", "|---|---|---|---|---|---|---|---|---|"]
    for _, r in df.iterrows():
        f = lambda v: "—" if pd.isna(v) else f"{100 * v:.1f}%"
        n = f"{r.n}" + (f"（OptiType {r.n_pair}）" if r.n_pair != r.n else "")
        lines.append(f"| {r.group} | {r.depth} | {n} | {f(r.hlapost)} | {f(r.optitype)} | {f(r.arcashla)} | "
                     f"{r['diff']:+.1f} [{r.lo:+.1f}, {r.hi:+.1f}] | {r.better}/{r.tie}/{r.worse} | {r.p_holm:.1g} |")
    return "\n".join(lines)


# ---- runtime and memory (from the /usr/bin/time records written by every run) ----------------------------------
rt = []
for ds, path in [("GEUVADIS 267", BK / "frozen_large/analysis_g/runtime_memory.tsv"), ("MAGE 196", mage_dir / "runtime_memory.tsv")]:
    t = pd.read_csv(path, sep="\t")
    rt.append(t.assign(ds=ds, rss_median_mb=t.rss_median_mb)[["ds", "tool", "depth", "n_runs", "wall_median_s", "rss_median_mb"]])
SC_RUNS = {"GSE205796": ("GSE205796_*", {"hlapost_imp": "hlapost"}), "GSE120221": ("G120_*", {"hlapost_f11": "hlapost"}),
           "GSE324622": ("TRI_*", {"hlapost_f11": "hlapost"}), "Minervina": ("MIN_*", {"hlapost_imp": "hlapost"})}
recs = []
for ds, (pat, ren) in SC_RUNS.items():
    for f in SC.glob(f"{pat}/runs/*/*/time.txt"):
        tool = ren.get(f.parent.name, f.parent.name)
        if tool not in TOOLS or (ds == "GSE120221" and f.parts[-5] == "G120_Q"):
            continue
        lines = open(f).read().strip().splitlines()
        if not lines or lines[0].startswith("Command"):   # non-zero exit: not a valid runtime
            continue
        w, k = lines[-1].split()[:2]
        recs.append(dict(ds=ds, tool=tool, depth=f.parent.parent.name.split("_")[0], wall=float(w), rss=float(k) / 1024))
s = pd.DataFrame(recs)
s = s.groupby(["ds", "tool", "depth"]).agg(n_runs=("wall", "size"), wall_median_s=("wall", "median"), rss_median_mb=("rss", "median")).reset_index()
runtime = pd.concat(rt + [s])
runtime["depth"] = runtime.depth.astype(str)
runtime.to_csv(OUT / "tables/runtime_memory.csv", index=False)


def fmt_rt(df, depths):
    lines = ["| 数据集 | 深度 | hlapost 时间 / 内存 | OptiType 时间 / 内存 | arcasHLA 时间 / 内存 |", "|---|---|---|---|---|"]
    for ds in df.ds.unique():
        for dep in depths:
            cell = []
            for t in TOOLS:
                r = df[(df.ds == ds) & (df.depth == dep) & (df.tool == t)]
                cell.append("—" if r.empty else f"{r.wall_median_s.iloc[0]:.1f} s / {r.rss_median_mb.iloc[0]:.0f} MB")
            if any(c != "—" for c in cell):
                lines.append(f"| {ds} | {dep} | " + " | ".join(cell) + " |")
    return "\n".join(lines)


print("MAGE source:", mage_dir, "(final)" if MAGE_FINAL else "(PRELIMINARY: full-depth OptiType retries pending)")
for name, df in [("overview", overview), ("bulk_by_read_length", bulk_rl), ("sc_by_read_length", sc_rl)]:
    print(f"\n## {name}\n{fmt(df)}")
print("\n## runtime bulk (median wall / median peak RSS)\n" + fmt_rt(runtime[runtime.ds.isin(["GEUVADIS 267", "MAGE 196"])], BULK_DEPTHS))
print("\n## runtime single cell\n" + fmt_rt(runtime[~runtime.ds.isin(["GEUVADIS 267", "MAGE 196"])], SC_DEPTHS))
