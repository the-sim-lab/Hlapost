#!/usr/bin/env python3
"""Parse bwa.kit typeHLA output (<workdir>/out.hla.top) into {"A": [...], "B": [...], "C": [...]} with 2-field names.
Each line of out.hla.top is the first GT line of one gene:
  <prefix>.hla  HLA-A*03:01:01  HLA-A*24:02:01  <#mismatches primary exons>  <#mismatches other exons>  <#exons used>
A gene missing from hla.top (no reads) is []. A line whose primary-exon mismatch count is 255 (the 8-bit cap in
typeHLA.js) is also treated as no call: then no assembled contig matched the exons, all genotypes tie, and typeHLA
just prints the first alleles in its list (A*01:01:01:01, B*08:01:01, C*04:09N)."""
import json
import sys
from pathlib import Path

calls = {l: [] for l in "ABC"}
top = Path(sys.argv[1]) / "out.hla.top"
if top.exists():
    for line in top.read_text().splitlines():
        f = line.split("\t")
        if len(f) < 3:
            continue
        al = [a.strip().replace("HLA-", "", 1) for a in f[1:3] if a.strip()]
        if not al:
            continue
        loc = al[0].split("*")[0]
        if len(f) > 3 and f[3].strip() == "255":
            continue
        if loc in calls and not calls[loc]:
            calls[loc] = ([":".join(a.split(":")[:2]) for a in al] * 2)[:2]
print(json.dumps(calls))
