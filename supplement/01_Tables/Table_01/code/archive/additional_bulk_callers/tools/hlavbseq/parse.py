#!/usr/bin/env python3
"""Parse HLA-VBSeq call_hla_digits.py output (<workdir>/report.d4.txt: Gene, Allele1, Allele2 at 4-digit = 2-field
resolution) into {"A": [...], "B": [...], "C": [...]}. A locus with a single reported allele (homozygous, or the
script's 'partly missing' het case with an empty Allele2) is repeated; a locus absent from the report is []."""
import json
import sys
from pathlib import Path

calls = {l: [] for l in "ABC"}
rep = Path(sys.argv[1]) / "report.d4.txt"
if rep.exists():
    for line in rep.read_text().splitlines()[1:]:
        f = line.rstrip("\n").split("\t")
        if len(f) < 2 or f[0] not in calls:
            continue
        al = [":".join(a.strip().split(":")[:2]) for a in f[1:3] if a.strip()]
        calls[f[0]] = (al * 2)[:2]
print(json.dumps(calls))
