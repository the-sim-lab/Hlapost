#!/usr/bin/env python3
"""STEP 1 of the large-scale frozen holdout evaluation: individual-level cohort audit.
Every catalogue row (run) gets an individual id, the split it belongs to and an exclusion reason.
An individual is excluded from the holdout if ANY of its runs was in smoke-4, pilot-20, val24, test24,
testB (development) or test-C. Rows without a usable diploid HLA-A/B/C truth are excluded as unscorable."""
import csv
import re
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path("/data/lab/data/research/bulk_graph_benchmark")
OUT = ROOT / "results/frozen_large"
SETS = [("smoke_4_samples.tsv", "development", "smoke-4 (early development)"),
        ("pilot_20_samples.tsv", "development", "pilot-20 (selected using truth ambiguity; early phase)"),
        ("validation_24_samples.tsv", "development", "val24"),
        ("test_24_samples.tsv", "development", "test24 (reported once, then used for v6 development)"),
        ("testB_24_samples.tsv", "development", "test-B (reported once, then used for v6 development)"),
        ("testC_24_samples.tsv", "test-C", "test-C (prespecified final test of frozen v6)")]
TOK = re.compile(r"^[ABC]\*\d{2,3}:(\d{2,4}|xx)(:\d{2})?[A-Z]?$")


def individual(r):
    if r["dataset_accession"] in ("ERP001942", "ERP000101"):
        return r["sample_id"].split(":")[-1]          # E-MTAB-197:NA07346 and NA07346 are the same person
    return f"{r['dataset_accession']}:{r['sample_id']}"   # no cross-dataset individual id available


def clean(field):
    if not field or field == "NA":
        return False
    haps = [h.strip() for h in field.split(";")]
    return len(haps) == 2 and all(TOK.match(a.strip()) for h in haps for a in h.split("/"))


rows = list(csv.DictReader(open(ROOT / "truth/sample_catalog.tsv"), delimiter="\t"))
touched = {}                                    # individual -> (split, reason)
for f, split, reason in SETS:
    for r in csv.DictReader(open(ROOT / "truth" / f), delimiter="\t"):
        ind = r["sample_id"].split(":")[-1] if not r["sample_id"].startswith(("SRP",)) else r["sample_id"]
        cat = [c for c in rows if c["run_accession"] == r["run_accession"]]
        if cat:
            ind = individual(cat[0])
        prev = touched.get(ind)
        if prev is None or (split == "development" and prev[0] == "test-C"):
            touched[ind] = (split, reason if prev is None else prev[1] + "; " + reason)
        elif reason not in prev[1]:
            touched[ind] = (prev[0], prev[1] + "; " + reason)
out = []
for r in rows:
    ind = individual(r)
    truth_ok = all(clean(r[f"HLA-{l}_truth"]) for l in "ABC")
    if ind in touched:
        split, why = touched[ind]
        reason = f"individual used in {why}"
    elif r["dataset_accession"] in ("SRP096329", "SRP198497"):
        split, reason = "excluded", "engineered mono-allelic cell line: no diploid A/B/C truth"
    elif not truth_ok:
        split, reason = "excluded", "no complete, parseable diploid HLA-A/B/C truth"
    else:
        split, reason = "holdout", ""
    out.append(dict(individual_id=ind, sample_id=r["sample_id"], run_id=r["run_accession"], dataset=r["dataset_accession"],
                    read_length=r["read_length"], population=r["population"][:30], truth_ABC_complete=truth_ok,
                    split=split, exclusion_reason=reason))
cols = list(out[0])
with open(OUT / "cohort_audit.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for o in out:
        fh.write("\t".join(str(o[c]) for c in cols) + "\n")
# individuals with several runs
runs_per_ind = Counter(o["individual_id"] for o in out)
split_of = defaultdict(set)
for o in out:
    split_of[o["split"]].add(o["individual_id"])
lines = [f"total catalogue rows (runs/samples): {len(out)}",
         f"total unique individuals: {len(runs_per_ind)}  (individuals with >1 run: {sum(v > 1 for v in runs_per_ind.values())})",
         f"by dataset: {dict(Counter(o['dataset'] for o in out))}"]
for s in ("development", "test-C", "excluded", "holdout"):
    so = [o for o in out if o["split"] == s]
    lines.append(f"{s:12s}: {len(split_of[s]):4d} individuals, {len(so):4d} runs; by dataset/read length: "
                 f"{dict(Counter((o['dataset'], o['read_length']) for o in so))}")
dev_sets = Counter()
for ind, (sp, why) in touched.items():
    dev_sets[sp] += 1
lines.append(f"individuals touched by any earlier set (from the set files): {dict(dev_sets)}")
lines.append(f"excluded reasons: {dict(Counter(o['exclusion_reason'] for o in out if o['split'] == 'excluded'))}")
(OUT / "cohort_audit_summary.txt").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
