#!/usr/bin/env python3
"""Parse HLAforest output (<workdir>/haplotypes.txt) -> {"A": [..], "B": [..], "C": [..]}.

haplotypes.txt (call-haplotypes.pl) has two lines per gene, one per haplotype, each listing the called lineage from the
gene group down to the deepest tier that passed the threshold, e.g.
    ROOT:A  ROOT:A:11  ROOT:A:11:01  ROOT:A:11:01:04
    ROOT:A  ROOT:A:01  ROOT:A:01:01  ROOT:A:01:01:01  ROOT:A:01:01:01:01
(the second line repeats the first when the tool calls the gene homozygous). Rule: the deepest node of each line,
truncated to 2 fields (A*11:01). If a haplotype only resolves to 1 field the 1-field name (A*11) is emitted
(scored as wrong at 2-field/G level). Missing gene -> [].
"""
import json
import sys
from pathlib import Path

LOCI = ("A", "B", "C")


def main(wd):
    calls = {l: [] for l in LOCI}
    p = Path(wd) / "haplotypes.txt"
    if not p.exists():
        return calls
    for line in p.read_text().splitlines():
        nodes = [n for n in line.strip().split("\t") if n.startswith("ROOT:")]
        if not nodes:
            continue
        gene = nodes[0].split(":")[1]
        if gene not in LOCI or len(nodes) < 2:
            continue
        fields = nodes[-1].split(":")[2:]          # ROOT:A:11:01:04 -> ['11','01','04']
        calls[gene].append(f"{gene}*{':'.join(fields[:2])}")
    for g in LOCI:
        c = calls[g][:2]
        calls[g] = (c * 2)[:2] if c else []
    return calls


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1])))
