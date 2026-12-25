#!/usr/bin/env python3
"""Parse RNA2HLA output: <workdir>/in/HLA/<sample>.HLAgenotype4digits.txt
Lines look like  'A<TAB>A*03:01<TAB>p1<TAB>A*24:02<TAB>p2'.  'no' = no allele. Alleles are reported as the tool
reports them, without applying the -c 0.05 confidence cut (which RNA2HLA only uses for its sample-comparison matrix).
If allele 2 is 'no' while allele 1 exists, the locus is treated as homozygous (allele 1 repeated)."""
import glob
import json
import os
import sys

wd = sys.argv[1]
out = {"A": [], "B": [], "C": []}
files = sorted(glob.glob(os.path.join(wd, "in", "HLA", "*.HLAgenotype4digits.txt")))


def norm(a):
    a = a.strip().strip("'").strip('"')
    if not a or a == "no" or "*" not in a:
        return None
    a = a.replace("HLA-", "")
    return ":".join(a.split(":")[:2])


if files:
    for line in open(files[0]):
        f = line.rstrip("\n").split("\t")
        if len(f) < 4 or f[0] not in out:
            continue
        a1, a2 = norm(f[1]), norm(f[3])
        calls = [a for a in (a1, a2) if a]
        if len(calls) == 1:
            calls *= 2
        out[f[0]] = calls
print(json.dumps(out))
