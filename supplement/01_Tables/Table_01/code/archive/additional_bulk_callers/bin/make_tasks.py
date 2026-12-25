#!/usr/bin/env python3
"""Write task lists (one line per run: set tag cond r1 r2) for bin/run_array.sh.
Usage: make_tasks.py <set> [--conds full,n1000_s1,...|priority|all] [--samples N] > tasks/<name>.tsv
Sets:
  geuvadis267  bulk GEUVADIS frozen test (75/76 bp PE), truth = truth/geuvadis267_truth.tsv
  mage196      bulk MAGE external test (150 bp PE),     truth = truth/mage196_truth.tsv
  smoke        4 GEUVADIS + 2 MAGE individuals at full, n1000_s1 and n100_s1 (for installation checks)
Paths default to the HiPerGator project tree; on another machine set HB_READS_GEUVADIS_FULL etc. (see README)."""
import argparse
import csv
import os
from pathlib import Path

BG = Path(os.environ.get("HB_BULK_ROOT", "/data/lab/data/research/bulk_graph_benchmark"))
SETS = {
    "geuvadis267": dict(truth=BG / "truth/large_holdout_samples.tsv", prefix="",
                        full=BG / "data/hla_reads", sub=BG / "results/frozen_large/reads"),
    "mage196": dict(truth=BG / "truth/mage_sbt_samples.tsv", prefix="MAGE_",
                    full=BG / "data/hla_reads", sub=BG / "results/mage_test/reads"),
}
LEVELS = [20000, 5000, 2000, 1000, 500, 200, 100]
PRIORITY = ["full", "n1000_s1", "n1000_s2", "n500_s1", "n500_s2", "n100_s1", "n100_s2"]
ALL = ["full"] + [f"n{l}_s{s}" for l in LEVELS for s in (1, 2)]
SMOKE = {"geuvadis267": ["HG00097", "HG00100", "NA20502", "NA19098"], "mage196": ["HG00113", "NA18501"]}


def lines(set_name, conds, samples=None):
    s = SETS[set_name]
    ids = [r["sample_id"] for r in csv.DictReader(open(s["truth"]), delimiter="\t")]
    if samples:
        ids = [i for i in ids if i in samples]
    for sid in ids:
        tag = s["prefix"] + sid.replace(":", "_")
        for c in conds:
            if c == "full":
                r1 = s["full"] / f"{s['prefix']}{sid}_R1.hla.fastq.gz"
                r2 = s["full"] / f"{s['prefix']}{sid}_R2.hla.fastq.gz"
            else:
                r1 = s["sub"] / tag / f"{c}_R1.fq.gz"
                r2 = s["sub"] / tag / f"{c}_R2.fq.gz"
            if r1.exists():
                yield "\t".join([set_name, tag, c, str(r1), str(r2)])


ap = argparse.ArgumentParser()
ap.add_argument("set", choices=list(SETS) + ["smoke"])
ap.add_argument("--conds", default="priority")
a = ap.parse_args()
conds = PRIORITY if a.conds == "priority" else ALL if a.conds == "all" else a.conds.split(",")
if a.set == "smoke":
    for st, ids in SMOKE.items():
        for ln in lines(st, ["full", "n1000_s1", "n100_s1"], set(ids)):
            print(ln)
else:
    for ln in lines(a.set, conds):
        print(ln)
