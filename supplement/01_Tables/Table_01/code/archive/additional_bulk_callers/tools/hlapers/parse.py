#!/usr/bin/env python3
"""Parse HLApers output (<workdir>/hlapers_genotypes.tsv) into the kit's JSON format.

hlapers_genotypes.tsv (written by script/write_final_genotypes.R via hlaseqlib::hla_genotype) has a header
'locus<TAB>allele' and up to two rows per locus; a homozygous call is written as two identical rows. Allele names are
the index sequence names, e.g. 'IMGT_A*02:01:01:01' or 'IMGT_A*02:01:01'. When several alleles had exactly identical
TPM and read counts, hla_genotype joins them with '-' ('IMGT_B*07:02:01-IMGT_B*07:02:13'); we keep the first listed
(they almost always share the 2-field name; NOTES.md documents this choice).
"""
import json
import os
import sys


def two_field(name):
    name = name.strip()
    if name.startswith("IMGT_"):
        name = name[5:]
    locus, _, fields = name.partition("*")
    return locus + "*" + ":".join(fields.split(":")[:2])


def main(wd):
    out = {"A": [], "B": [], "C": []}
    path = os.path.join(wd, "hlapers_genotypes.tsv")
    if os.path.exists(path):
        with open(path) as fh:
            header = fh.readline().rstrip("\n").split("\t")
            il, ia = header.index("locus"), header.index("allele")
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) <= max(il, ia) or f[ia] in ("", "NA"):
                    continue
                locus = f[il].strip()
                if locus in out and len(out[locus]) < 2:
                    out[locus].append(two_field(f[ia].split("-")[0]))
    for l in out:
        if len(out[l]) == 1:
            out[l] = out[l] * 2
    print(json.dumps(out))


if __name__ == "__main__":
    main(sys.argv[1])
