"""Parse a HISAT-genotype 1.3 report -> {"A": [...], "B": [...], "C": [...]} (stdlib only).

The report (<workdir>/hisatgenotype_out/*.report) lists, per gene, the EM result as full-resolution alleles ranked by
abundance (only alleles >= 1%, at most 10):
        1 ranked A*02:01:01:03 (abundance: 34.89%)
        2 ranked A*02:01:01:10 (abundance: 24.69%)
        3 ranked A*03:01:01:07 (abundance: 18.20%)
Calling at 2-field follows HISAT-genotype's own summariser (`hisatgenotype_toolkit parse-results --trim 2`,
hisatgenotype_tools/hisatgenotype_parse_results.py + typing_common.call_nuance_results/build_tree):
abundances are summed per 2-field allele, groups are sorted by summed abundance, and groups < 0.2 are dropped.
The genotype is the top-2 remaining 2-field alleles; if only one remains the locus is homozygous (repeated).
(Taking the raw rank-1/rank-2 alleles would call the example above A*02:01 homozygous although the second
haplotype is A*03:01 -- see research/baselines/GRAPH_METHODS_REAL_DATA.md section 2.3.)
"""
import glob
import json
import os
import re
import sys

RANKED = re.compile(r"^\s*(?:\*\*\*\s+)?\d+\s+ranked\s+(\S+)\s+\(abundance:\s*([0-9.]+)%\)")
MIN_SCORE = 0.2   # parse-results filter (tup[1] < 0.2 -> skipped)


def two_field(a):
    return ":".join(a.split(":")[:2])


def main(wd):
    out = {l: [] for l in "ABC"}
    reports = sorted(glob.glob(os.path.join(wd, "hisatgenotype_out", "*.report"))) or \
        sorted(glob.glob(os.path.join(wd, "**", "*.report"), recursive=True))
    if not reports:
        sys.stderr.write("parse.py: no .report under %s\n" % wd)
        return out
    if len(reports) > 1:
        sys.stderr.write("parse.py: %d reports, using %s\n" % (len(reports), reports[0]))
    scores = {}
    with open(reports[0]) as fh:
        for line in fh:
            m = RANKED.match(line)
            if not m:
                continue
            allele, pct = m.group(1), float(m.group(2))
            gene = allele.split("*")[0]
            g = scores.setdefault(gene, {})
            key = two_field(allele)
            g[key] = g.get(key, 0.0) + round(pct / 100.0, 4)
    for locus in out:
        if locus not in scores:
            continue
        ranked = sorted(scores[locus].items(), key=lambda kv: (kv[1], len(kv[0])), reverse=True)
        kept = [a for a, s in ranked if s >= MIN_SCORE] or [ranked[0][0]]
        calls = kept[:2]
        out[locus] = calls * 2 if len(calls) == 1 else calls
    return out


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1])))
