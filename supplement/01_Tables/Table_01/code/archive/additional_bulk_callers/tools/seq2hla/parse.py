"""Parse seq2HLA 2.3 class I output -> {"A": [...], "B": [...], "C": [...]} (stdlib only).

Reads <workdir>/*-ClassI-class.HLAgenotype4digits:
    #Locus  Allele 1  Confidence  Allele 2  Confidence
    A       A*03:01   0.0123      A*24:02'  0.0865
- A trailing "'" marks an ambiguous 4-digit call (several 4-digit alleles possible; the alternatives are listed
  in <prefix>.ambiguity). seq2HLA's reported allele is already its most probable one, so we keep it and drop "'".
- "no" = no call for that allele. seq2HLA writes allele 1 again as allele 2 for a homozygous locus; if only one of
  the two alleles is called we repeat it (homozygous), if neither, the locus is [].
"""
import glob
import json
import os
import sys


def two_field(a):
    return ":".join(a.split(":")[:2])


def main(wd):
    out = {l: [] for l in "ABC"}
    files = sorted(glob.glob(os.path.join(wd, "*-ClassI-class.HLAgenotype4digits")))
    if not files:
        sys.stderr.write("parse.py: no *-ClassI-class.HLAgenotype4digits in %s\n" % wd)
        return out
    with open(files[0]) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            locus = f[0].strip()
            if locus not in out:
                continue
            calls = []
            for a in (f[1] if len(f) > 1 else "", f[3] if len(f) > 3 else ""):
                a = a.strip().rstrip("'")
                if "*" not in a:          # "no", "NA", "" -> no call
                    continue
                calls.append(two_field(a))
            if len(calls) == 1:
                calls = calls * 2
            out[locus] = calls
    return out


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1])))
