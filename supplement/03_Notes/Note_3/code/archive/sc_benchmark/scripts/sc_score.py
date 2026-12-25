#!/usr/bin/env python3
"""Score sc runs against truth/sc_dev_truth.tsv at G-group level (and strict 2-field).
Usage: sc_score.py <sample>:<individual> [...]  -> results/sc_scores.tsv + printed summary."""
import json
import os
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, "/data/lab/data/research/bulk_graph_benchmark/scripts")
sys.path.insert(0, "/data/lab/data/research/bulk_graph_benchmark/scripts/frozen_large")
from score_validation24 import parse_truth, locus_score, arcas_calls, optitype_calls  # noqa: E402
from analyze_frozen_large import locus_score_g  # noqa: E402

ROOT = Path("/data/lab/data/research/sc_benchmark")
LOCI = "ABC"
truth = {}
for i, line in enumerate(open(ROOT / os.environ.get("SC_TRUTH", "truth/sc_dev_truth.tsv"))):
    f = line.rstrip("\n").split("\t")
    if i:
        truth[f[0]] = {l: parse_truth(f[1 + j]) for j, l in enumerate(LOCI)}
rows = []
for arg in sys.argv[1:]:
    sample, ind = arg.split(":")
    R = ROOT / "results" / sample
    nreads = {}
    for line in open(R / "subsets.tsv"):
        if not line.startswith("#") and not line.startswith("condition"):
            c, ncell, nr = line.split()
            nreads[c] = (int(ncell), int(nr))
    for d in sorted((R / "runs").iterdir()):
        cond = d.name
        for tool in ("hlapost", "hlapost_imp", "hlapost_v8", "hlapost_v9", "hlapost_v10", "hlapost_v10m", "hlapost_f11", "hlapost_f12", "optitype", "arcashla"):
            if tool.startswith("hlapost"):
                p = d / tool / "result.json"
                calls = {l: (json.load(open(p))[l] or {}).get("call") for l in LOCI} if p.exists() else None
                if not (d / tool).exists():
                    continue
            else:
                calls = (arcas_calls if tool == "arcashla" else optitype_calls)(d) if (d / tool).exists() else None
            for l in LOCI:
                c = (calls or {}).get(l)
                s2 = locus_score(c, truth[ind][l]) if c else 0
                sg = locus_score_g(c, truth[ind][l]) if c else 0
                rows.append((sample, ind, cond, nreads[cond][0], nreads[cond][1], tool, l, " + ".join(c) if c else "NO_CALL", s2 or 0, sg or 0))
with open(ROOT / os.environ.get("SC_OUT", "results/sc_scores.tsv"), "w") as fh:
    fh.write("sample\tindividual\tcondition\tcells\thla_reads\ttool\tlocus\tcall\tscore_2field\tscore_g\n")
    fh.writelines("\t".join(map(str, r)) + "\n" for r in rows)
agg = defaultdict(lambda: [0, 0, 0])
for r in rows:
    cond = r[2]; key = (r[0], cond.split("_s")[0] if cond.startswith("c") else cond.rsplit("_", 1)[0], cond.rsplit("_", 1)[1], r[5])
    agg[key][0] += r[9]; agg[key][1] += 2; agg[key][2] = r[3]
for k in sorted(agg, key=lambda k: (k[0], k[2], -agg[k][2], k[3])):
    print(*k, f"cells={agg[k][2]}", f"G-acc={agg[k][0]}/{agg[k][1]}", sep="\t")
