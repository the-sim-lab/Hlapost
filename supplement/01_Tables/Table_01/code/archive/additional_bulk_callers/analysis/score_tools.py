#!/usr/bin/env python3
"""Score every finished run (results/<tool>/<set>/<tag>/<cond>/calls.json) against truth, at G-group (primary) and
strict 2-field resolution, with the same rules as the hlapost benchmark:
  - a called allele matches a truth position if it equals one of the accepted 2-field alternatives, or (G) shares an
    IMGT G group (identical exons 2+3) with one of them; best of the two pairings; 0-2 correct alleles per locus;
  - no call at a locus = 0 correct;  accuracy = correct alleles / 2, averaged over loci, then seeds, per individual.
Usage:
  score_tools.py smoke [tool ...]   per-run table for installation checks
  score_tools.py all                long table analysis/scores_long.tsv + summary analysis/accuracy_by_tool_depth.tsv
The existing hlapost / OptiType / arcasHLA results of the same inputs are read from the benchmark's
predictions_all.tsv files (HB_PRED_GEUVADIS / HB_PRED_MAGE) so all tools end up in one table."""
import csv
import json
import os
import sys
from collections import defaultdict
from pathlib import Path

KIT = Path(__file__).resolve().parents[1]
TRUTH = {"geuvadis267": (KIT / "truth/geuvadis267_truth.tsv", ""), "mage196": (KIT / "truth/mage196_truth.tsv", "MAGE_")}
PRED = {"geuvadis267": Path(os.environ.get("HB_PRED_GEUVADIS", KIT / "analysis/existing_predictions/geuvadis267_predictions_all.tsv")),
        "mage196": Path(os.environ.get("HB_PRED_MAGE", KIT / "analysis/existing_predictions/mage196_predictions_all.tsv"))}
LOCI = "ABC"


def two_field(a):
    return ":".join(a.split(":")[:2])


def parse_truth(field):
    haps = []
    for h in field.split(";"):
        alts = set()
        for a in h.strip().split("/"):
            a = a.strip()
            alts.add(a[:-3] if a.endswith(":xx") else two_field(a))
        haps.append(alts)
    return haps


_G = defaultdict(set)
for line in open(KIT / "ref/hla_nom_g.txt"):
    if line.startswith("#"):
        continue
    loc, als, grp = line.strip().split(";")
    for a in als.split("/"):
        t = loc + ":".join(a.split(":")[:2])
        _G[t].add(loc + grp if grp else t)


def m2(c, hap):
    return any(c == t or (":" not in t and c.startswith(t + ":")) for t in hap)


def mg(c, hap):
    return m2(c, hap) or any(_G.get(c, {c}) & _G.get(t, {t}) for t in hap if ":" in t)


def score(calls, haps, f):
    if not calls:
        return 0
    c1, c2 = (calls * 2)[:2]
    h1, h2 = haps
    return max(f(c1, h1) + f(c2, h2), f(c1, h2) + f(c2, h1))


def truth_of(set_name):
    path, pre = TRUTH[set_name]
    return {pre + r["sample_id"].replace(":", "_"): {l: parse_truth(r[f"HLA-{l}_truth"]) for l in LOCI}
            for r in csv.DictReader(open(path), delimiter="\t")}


def read_time(d):
    try:
        w, k = open(d / "time.txt").read().strip().splitlines()[-1].split()[:2]
        return float(w), float(k) / 1024
    except Exception:
        return "", ""


def new_tool_rows(tools=None):
    for tdir in sorted((KIT / "results").glob("*")):
        if tools and tdir.name not in tools:
            continue
        for set_name in TRUTH:
            truth = truth_of(set_name)
            for cj in sorted((tdir / set_name).glob("*/*/calls.json")):
                tag, cond = cj.parts[-3], cj.parts[-2]
                if tag not in truth:
                    continue
                try:
                    calls = json.load(open(cj))
                except Exception:
                    calls = {}
                wall, rss = read_time(cj.parent)
                for l in LOCI:
                    c = [two_field(a) for a in calls.get(l, [])][:2]
                    yield dict(tool=tdir.name, set=set_name, sample=tag, cond=cond, locus=l, call=" + ".join(c) or "NO_CALL",
                               score_g=score(c, truth[tag][l], mg), score_2f=score(c, truth[tag][l], m2), wall_s=wall, rss_mb=rss)


def existing_rows():
    for set_name, p in PRED.items():
        if not p.exists():
            continue
        truth = truth_of(set_name)
        for r in csv.DictReader(open(p), delimiter="\t"):
            tag = r["sample"].replace(":", "_")
            if tag not in truth:
                continue
            c = [] if r["call"] == "NO_CALL" else [two_field(a.strip()) for a in r["call"].split("+")]
            yield dict(tool=r["tool"], set=set_name, sample=tag, cond=r["cond"], locus=r["locus"], call=r["call"],
                       score_g=score(c, truth[tag][r["locus"]], mg), score_2f=score(c, truth[tag][r["locus"]], m2),
                       wall_s=r.get("wall_s", ""), rss_mb=r.get("peak_rss_mb", ""))


def depth(cond):
    return "full" if cond == "full" else cond.split("_")[0][1:]


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "all"
    if mode == "smoke":
        tools = sys.argv[2:] or None
        rows = list(new_tool_rows(tools))
        per = defaultdict(lambda: [0, 0, 0, ""])
        for r in rows:
            k = (r["tool"], r["sample"], r["cond"])
            per[k][0] += r["score_g"]; per[k][1] += r["score_2f"]; per[k][2] += 2
            per[k][3] = r["wall_s"]
        print("tool\tsample\tcond\tacc_G\tacc_2field\twall_s")
        for k, (g, f, n, w) in sorted(per.items()):
            print(*k, f"{g / n:.3f}", f"{f / n:.3f}", w, sep="\t")
        sys.exit()
    rows = list(new_tool_rows()) + list(existing_rows())
    out = KIT / "analysis"
    with open(out / "scores_long.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0]), delimiter="\t")
        w.writeheader(); w.writerows(rows)
    # per individual: mean over loci and seeds; then mean over individuals
    ind = defaultdict(lambda: defaultdict(list))
    for r in rows:
        ind[(r["tool"], r["set"], depth(r["cond"]))][r["sample"]].append((r["score_g"] / 2, r["score_2f"] / 2))
    summ = []
    for (tool, s, dep), d in sorted(ind.items()):
        g = [sum(x for x, _ in v) / len(v) for v in d.values()]
        f = [sum(y for _, y in v) / len(v) for v in d.values()]
        summ.append(dict(tool=tool, set=s, depth=dep, n_individuals=len(d), acc_G=round(sum(g) / len(g), 4),
                         acc_2field=round(sum(f) / len(f), 4)))
    with open(out / "accuracy_by_tool_depth.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, list(summ[0]), delimiter="\t")
        w.writeheader(); w.writerows(summ)
    print(f"{len(rows)} locus rows -> {out}/scores_long.tsv, accuracy_by_tool_depth.tsv")
