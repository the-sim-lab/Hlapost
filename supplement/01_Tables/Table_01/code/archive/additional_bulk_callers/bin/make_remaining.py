#!/usr/bin/env python3
"""Write, for every tool, the task lines that still need running: a run counts as done when its latest status
line (results/<tool>/status/*.txt, rerun files read last) has exit=0, or exit=3 (= documented unsupported input,
e.g. single-end for a paired-end-only tool). Reads the CURRENT task lists, so regenerate those first on a new
machine (bin/make_tasks.py with HB_BULK_ROOT set) and the read paths will be the new ones.
Usage: make_remaining.py [--sets geuvadis267,mage196] [--suffix priority]
Output: tasks/remaining/<tool>_<set>.tsv and a count table on stdout."""
import argparse
import glob
import os
from pathlib import Path

KIT = Path(__file__).resolve().parents[1]
ap = argparse.ArgumentParser()
ap.add_argument("--sets", default="geuvadis267,mage196")
ap.add_argument("--suffix", default="priority")
a = ap.parse_args()
out = KIT / "tasks/remaining"
out.mkdir(parents=True, exist_ok=True)
tools = sorted(p.name for p in (KIT / "tools").iterdir() if (p / "run.sh").exists())
print("tool\tset\tdone\tremaining")
for tool in tools:
    sdir = KIT / "results" / tool / "status"
    files = sorted(glob.glob(str(sdir / "*.txt")), key=lambda f: ("rerun" in os.path.basename(f), f))
    last = {}
    for f in files:
        for line in open(f):
            p = line.split()
            if len(p) >= 5 and p[4].startswith("exit="):
                last[(p[1], p[2], p[3])] = p[4][5:]
    for s in a.sets.split(","):
        tasks = KIT / "tasks" / f"{s}_{a.suffix}.tsv"
        rem = [ln for ln in open(tasks) if last.get(tuple(ln.split("\t")[:3])) not in ("0", "3")]
        (out / f"{tool}_{s}.tsv").write_text("".join(rem))
        n = sum(1 for _ in open(tasks))
        print(f"{tool}\t{s}\t{n - len(rem)}\t{len(rem)}")
