#!/usr/bin/env python3
"""Parse HLAminer HPRA output (<workdir>/HLAminer_HPRA.csv) -> {"A": [..], "B": [..], "C": [..]}.

Rule (HLAminer README, OUTPUT FILES: "Predictions are listed by HLA gene and ranked by highest score.
Predictions 1) and 2) are expected to represent the two alleles for each."):
  - for each of HLA-A/B/C take "Prediction #1" and "Prediction #2" (each is an allele group, e.g. A*26); a group printed
    as "Prediction #1 - X (same score as above)" (tie) is taken in listed order, i.e. the first two listed groups of rank <=2;
  - within a prediction, alleles are listed by decreasing score; the first (top-scoring) allele line is the call;
  - trailing P/G/N/L/S/Q/C/A letters are dropped and the name is truncated to 2 fields (A*36:01P -> A*36:01);
  - only Prediction #1 present -> homozygous call (repeated); no prediction -> [].
"""
import json
import re
import sys
from pathlib import Path

LOCI = ("A", "B", "C")


def two_field(a):
    a = a.strip()
    a = re.sub(r"[A-Z]+$", "", a.split("*", 1)[1]) if "*" in a else a
    return ":".join(a.split(":")[:2])


def parse(csv_path):
    calls = {l: [] for l in LOCI}
    if not csv_path.exists():
        return calls
    # ordered list of prediction blocks per gene: [(rank, first allele), ...]; a group tied with the previous one is
    # printed as "Prediction #k - X (same score as above)" and counts as its own block
    gene, block, blocks = None, None, {}
    for line in csv_path.read_text().splitlines():
        s = line.strip()
        m = re.match(r"^HLA-(\S+)$", s)
        if m:
            gene, block = m.group(1), None
            continue
        if s.startswith("SUMMARY") or s.startswith("---"):
            gene, block = None, None
            continue
        m = re.match(r"^Prediction #(\d+)\s*-", s)
        if m and gene:
            block = [int(m.group(1)), None]
            blocks.setdefault(gene, []).append(block)
            continue
        if gene in LOCI and block is not None and block[1] is None and "*" in s and "," in s:
            name = s.split(",")[0]
            if name.split("*")[0] == gene:
                block[1] = f"{gene}*{two_field(name)}"
    for g in LOCI:
        alle = [a for r, a in blocks.get(g, []) if r <= 2 and a][:2]
        if alle:
            calls[g] = (alle * 2)[:2]
    return calls


if __name__ == "__main__":
    print(json.dumps(parse(Path(sys.argv[1]) / "HLAminer_HPRA.csv")))
