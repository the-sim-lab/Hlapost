#!/usr/bin/env python3
"""Score the held-out validation-24 runs (fixed scHLAcount +/- G-group post-processing, arcasHLA,
OptiType) against SSOP/SBT truth with phase-ambiguity strings.

Truth format per locus: "<hap1 alternatives>; <hap2 alternatives>", alternatives separated by '/',
e.g. "A*01:01/A*01:04; A*32:01:00". A called 2-field allele matches a haplotype if it is one of that
haplotype's alternatives (3-field entries like A*32:01:00 reduced to 2-field; 'A*68:xx' = any A*68).
Locus score = best assignment of the two calls to the two haplotypes (0, 1 or 2)."""
import csv
import glob
import json
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gcall_postprocess import group_of, G_REP  # noqa: E402  (same G-group rule as development)

ROOT = Path("/data/lab/data/research/bulk_graph_benchmark")
VAL = ROOT / "results" / "val24"
LOCI = ["A", "B", "C"]


def two_field(a):
    return ":".join(a.split(":")[:2])


def parse_truth(field):
    haps = []
    for h in field.split(";"):
        alts = set()
        for a in h.strip().split("/"):
            a = a.strip()
            alts.add(a[:-3] if a.endswith(":xx") else two_field(a))  # 'A*68:xx' -> prefix 'A*68'
        haps.append(alts)
    return haps


def m(call, hap):
    return any(call == t or (":" not in t and call.startswith(t + ":")) for t in hap)


def locus_score(calls, haps):
    if not calls:
        return None
    c1, c2 = (calls * 2)[:2]
    h1, h2 = haps
    return max(m(c1, h1) + m(c2, h2), m(c1, h2) + m(c2, h1))


def schla_calls(d, v, grouped):
    fa = d / f"pl_{v}" / "cds_pseudoaln.fasta"
    if not fa.exists():
        return None
    calls = defaultdict(list)
    for line in open(fa):
        if line.startswith(">"):
            name = line[1:].split()[1]
            calls[name.split("*")[0]].append(G_REP.get(group_of(name), two_field(name)) if grouped else two_field(name))
    return calls


def arcas_calls(d):
    js = glob.glob(str(d / "arcashla" / "*.genotype.json"))
    if not js:
        return None
    g = json.load(open(js[0]))
    return {l: [two_field(a) for a in g.get(l, [])] for l in LOCI}


def optitype_calls(d):
    res = sorted(glob.glob(str(d / "optitype" / "*" / "*_result.tsv")))
    if not res:
        return None
    row = list(csv.DictReader(open(res[-1]), delimiter="\t"))[0]
    return {l: [row[f"{l}1"], row[f"{l}2"]] for l in LOCI if row.get(f"{l}1")}


def main():
    samples = list(csv.DictReader(open(ROOT / "truth" / "validation_24_samples.tsv"), delimiter="\t"))
    methods = {
        "scHLAcount_fixhom_min32+G": lambda d: schla_calls(d, "fixhom_min32", True),
        "scHLAcount_fixhom_min32":   lambda d: schla_calls(d, "fixhom_min32", False),
        "scHLAcount_fixhom_min40+G": lambda d: schla_calls(d, "fixhom_min40", True),
        "scHLAcount_ORIGINAL":       lambda d: schla_calls(d, "orig_min40", False),   # unmodified binary
        "scHLAcount_orig_min32":     lambda d: schla_calls(d, "orig_min32", False),   # only threshold changed
        "arcasHLA":                  arcas_calls,
        "OptiType":                  optitype_calls,
    }
    rows = []
    for s in samples:
        d = VAL / s["sample_id"].replace(":", "_")
        rl = "37bp" if s["read_length"] == "37" else "75bp"
        for mname, fn in methods.items():
            calls = fn(d) if d.exists() else None
            for l in LOCI:
                sc = locus_score(calls.get(l, []), parse_truth(s[f"HLA-{l}_truth"])) if calls else None
                rows.append([s["sample_id"], rl, mname, f"HLA-{l}", s[f"HLA-{l}_truth"],
                             "/".join(calls.get(l, [])) if calls else "-", "NA" if sc is None else sc])
    with open(VAL / "per_locus.tsv", "w") as fh:
        fh.write("sample\tread_len\tmethod\tlocus\ttruth\tcall\tscore\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    print(f"{'method':28s} {'group':6s} {'loci exact':>14s} {'alleles':>12s} {'no call':>8s}")
    for mname in methods:
        for grp in ["37bp", "75bp", "all"]:
            sel = [r for r in rows if r[2] == mname and (grp == "all" or r[1] == grp)]
            scored = [r for r in sel if r[6] != "NA"]
            ex = sum(r[6] == 2 for r in scored)
            al = sum(r[6] for r in scored)
            print(f"{mname:28s} {grp:6s} {ex:>5d}/{len(sel):<8d} {al:>4d}/{2*len(sel):<7d} {len(sel)-len(scored):>6d}")
    print(f"\nper-locus table: {VAL/'per_locus.tsv'}")


if __name__ == "__main__":
    main()
