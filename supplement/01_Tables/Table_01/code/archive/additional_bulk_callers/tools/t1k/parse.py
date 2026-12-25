#!/usr/bin/env python3
"""python parse.py <workdir>  ->  {"A": [...], "B": [...], "C": [...]} from T1K's t1k_genotype.tsv.
T1K genotype.tsv columns (README "Input/Output"):
  gene  num_diff_alleles  allele_1 abundance_1 quality_1  allele_2 abundance_2 quality_2  secondary_alleles
Missing / homozygous second allele is the placeholder ". 0 -1".  T1K's README: "We recommend to ignore alleles with
quality less or equal to 0" -> an allele is part of T1K's call iff its name is not "." and quality > 0.
If an allele field lists tied alleles ("X,Y") the first one is taken.  One retained allele -> homozygous (duplicated);
none -> [].  Names are cut to 2 fields (HLA-A*02:01:01 -> A*02:01)."""
import json
import sys
from pathlib import Path


def two_field(name):
    name = name.split(",")[0].strip()
    if name.startswith("HLA-"):
        name = name[4:]
    return ":".join(name.split(":")[:2])


def main(wd):
    out = {l: [] for l in "ABC"}
    files = sorted(Path(wd).glob("*_genotype.tsv"))
    if not files:
        print(json.dumps(out)); return
    for line in open(files[0]):
        f = line.rstrip("\n").split("\t")
        if len(f) < 8 or f[0] not in ("HLA-A", "HLA-B", "HLA-C"):
            continue
        calls = []
        for name, qual in ((f[2], f[4]), (f[5], f[7])):
            try:
                q = float(qual)
            except ValueError:
                q = -1
            if name != "." and q > 0:
                calls.append(two_field(name))
        out[f[0][4:]] = (calls * 2)[:2]
    print(json.dumps(out))


if __name__ == "__main__":
    main(sys.argv[1])
