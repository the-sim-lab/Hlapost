from collections import Counter, defaultdict
import csv
from pathlib import Path
import sys

archive = Path("/data/archive/HLA/HLA_transfer_20261023/1_code_results_docs/sc_benchmark/results/MCC/pileup")
site_ref_alt = {}
for r in csv.DictReader((archive / "diff_sites.tsv").open(), delimiter="\t"):
    site_ref_alt[r["contig"], int(r["pos"])] = r["ref_base_alleleA"], r["alt_base_alleleB"]

archived = defaultdict(dict)
for r in csv.DictReader((archive / "site_counts.tsv").open(), delimiter="\t"):
    archived[r["group"]][r["contig"], int(r["pos"])] = (int(r["count_alleleA"]), int(r["count_alleleB"]), int(r["other"]))

def base_counts(base_str, qual_str, quality_threshold):
    if base_str == qual_str == '*':
        return Counter()
    i = 0
    q = 0
    counted = Counter()
    while i < len(base_str):
        b = base_str[i]
        if b == '^':
            i += 2
        elif b == '$':
            i += 1
        elif b in '+-':
            i += 1
            end_num = i
            while base_str[end_num].isdigit():
                end_num += 1
            i = end_num + int(base_str[i:end_num])
        else:
            if ord(qual_str[q]) - 33 >= quality_threshold:
                counted[b.upper()] += 1
            i += 1
            q += 1
    assert q == len(qual_str)
    return counted


groups = ("PBMC_immune", "tumor_cell", "tumor_sample_immune")
for p in sys.argv[1:]:
    with open(p) as source:
        raw = [line.rstrip("\n").split("\t") for line in source]
    for threshold in (0, 10, 13, 15, 18, 20, 25, 30):
        group_matches = []
        decoded = defaultdict(dict)
        for row in raw:
            key = row[0], int(row[1])
            a, b = site_ref_alt[key]
            n_groups = (len(row) - 3) // 3
            for i, group in enumerate(groups[:n_groups]):
                count = base_counts(row[4 + 3*i], row[5 + 3*i], threshold)
                ref = count["."] + count[","] + count[a]
                alt = count[b]
                others = sum(count[x] for x in "ACGTN" if x not in (a,b))
                decoded[group][key] = (ref, alt, others)
        for group, sites in decoded.items():
            group_matches.append((group, sum(v[:2] == archived[group][k][:2] for k,v in sites.items()), len(sites)))
        print(p, threshold, group_matches)
        if len(decoded) < 3:
            decoded["tumor_sample_immune"] = archived["tumor_sample_immune"]
        selected = defaultdict(list)
        for k, (ta, tb, _) in decoded["tumor_cell"].items():
            pa, pb, _ = decoded["PBMC_immune"][k]
            ia, ib, _ = decoded["tumor_sample_immune"][k]
            if min(ta + tb, pa + pb, ia + ib) >= 10:
                selected[k[0][0]].append(ta*(pa+pb)<pa*(ta+tb))
        print({k: (sum(v), len(v)) for k,v in selected.items()})
