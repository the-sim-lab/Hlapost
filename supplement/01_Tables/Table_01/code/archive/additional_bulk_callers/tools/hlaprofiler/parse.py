#!/usr/bin/env python3
"""Parse HLAProfiler predict output <workdir>/out/sample/sample.HLATypes.txt.
For every gene HLAProfiler writes up to 20 candidate allele pairs sorted by Final_score (descending); the FIRST row of a
gene is the prediction (HLAPredict.pm sorts @topPairs by final score). Columns: Allele1_Accession, Allele2_Accession,
Allele1, Allele2, ... Gene rows with < 100 filtered reads read 'HLA HLA <GENE> <GENE> - ... Not enough reads to make call'
-> no call. Homozygous calls are reported as the same allele twice. Names are truncated to 2 fields."""
import glob
import json
import os
import re
import sys

wd = sys.argv[1]
out = {"A": [], "B": [], "C": []}
seen = set()
NAME = re.compile(r"(?:HLA-)?([A-Z0-9]+)\*(\d+:\d+)")
files = sorted(glob.glob(os.path.join(wd, "out", "*", "*.HLATypes.txt")))
if files:
    with open(files[0]) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        i1, i2 = header.index("Allele1"), header.index("Allele2")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) <= i2:
                continue
            gene = f[i1].split("*")[0].replace("HLA-", "")
            if gene in seen:          # only the top-ranked pair of each gene
                continue
            seen.add(gene)
            if gene not in out:
                continue
            calls = []
            for field in (f[i1], f[i2]):
                m = NAME.search(field)
                if m and m.group(1) == gene:
                    calls.append(f"{gene}*{m.group(2)}")
            out[gene] = calls * 2 if len(calls) == 1 else calls
print(json.dumps(out))
