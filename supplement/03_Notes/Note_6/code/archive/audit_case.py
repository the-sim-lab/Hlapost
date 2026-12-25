import csv
import gzip
import itertools
import json
import math
from pathlib import Path
import random
import re
import statistics

archive = Path("/data/archive/HLA/HLA_transfer_20261023/1_code_results_docs/sc_benchmark/results/MCC")
deposit = Path("/data/archive/HLApost_data_deposit_v1/case_study")


def records(path):
    with path.open() as source:
        yield from csv.DictReader(source, delimiter="\t")


def read_json(path):
    return json.loads(path.read_text())


group_names = {
    "blood_immune": "PBMC_immune",
    "tumour": "tumor_cell",
    "tumour_immune": "tumor_sample_immune",
}
betas = {}
for s in records(deposit / "cell_group_fractions.tsv"):
    group = group_names[s["cell_group"]]
    locus = s["locus"]
    model = read_json(archive / "beta" / (group + ".json"))[locus]["beta"]
    arcas = read_json(archive / "arcas" / group / "q.quant.alleles.json")[locus]
    expect = [float(s[key]) for key in ("hlapost_fraction", "hlapost_ci95_low", "hlapost_ci95_high")]
    actual = [model["beta_median"], *model["ci95"]]
    assert [round(v, 4) for v in actual] == expect
    assert model["allele_a"] == arcas["allele1"] and model["allele_b"] == arcas["allele2"]
    ratio = arcas["allele1_count"] / (arcas["allele1_count"] + arcas["allele2_count"])
    assert ratio == float(s["arcashla_fraction"])
    betas[(group, locus)] = model
    print("Group", group, locus, s["cells"], [round(v * 100, 4) for v in actual], f'arcas {arcas["allele1_count"]}/{arcas["allele1_count"] + arcas["allele2_count"]}={ratio:.6%}')

for s in records(deposit / "tumour_subsampling.tsv"):
    group = f'tumor_cell_c{s["tumour_cells"]}_s{s["replicate"]}'
    model = read_json(archive / "beta" / (group + ".json"))[s["locus"]]["beta"]
    expect = [float(s[key]) for key in ("hlapost_fraction", "hlapost_ci95_low", "hlapost_ci95_high")]
    actual = [model["beta_median"], *model["ci95"]]
    assert [round(v, 4) for v in actual] == expect and actual[-1] < 0.2
    if s["tumour_cells"] == "50":
        print("50-cell subset", s["replicate"], s["locus"], [round(v * 100, 4) for v in actual])

site_counts = {"PBMC_immune": {}, "tumor_cell": {}}
for row in records(archive / "pileup" / "site_counts.tsv"):
    if row["group"] not in site_counts:
        continue
    a, b = int(row["count_alleleA"]), int(row["count_alleleB"])
    site_counts[row["group"]][row["contig"][0], int(row["pos"])] = (a, b)
for pmin in (1, 5, 10, 20, 30, 50, 100):
    for tmin in (1, 5, 10, 20, 30, 50, 100):
        compare = {k: [] for k in "ABC"}
        for key, (pa, pb) in site_counts["PBMC_immune"].items():
            ta, tb = site_counts["tumor_cell"].get(key, (0, 0))
            if pa + pb >= pmin and ta + tb >= tmin:
                compare[key[0]].append((ta * (pa + pb) < pa * (ta + tb), ta * (pa + pb) == pa * (ta + tb)))
        result = [(sum(a for a, eq in s), len(s), sum(eq for a, eq in s)) for s in compare.values()]
        if [(a, n) for a, n, eq in result] == [(18, 32), (35, 35), (24, 25)]:
            print("matching site filters", pmin, tmin, result)


def barcodes(group):
    with gzip.open(archive / "reads" / (group + ".fq.gz"), "rt") as source:
        return {head.rstrip().rsplit("_", 2)[1] for head in itertools.islice(source, 0, None, 4)}


tumour_barcodes = sorted(barcodes("tumor_cell"))
categories = [50, 100, 200, 500, 1000, 2000]
for n in categories:
    sets = []
    for seed in range(1, 6):
        observed = barcodes(f"tumor_cell_c{n}_s{seed}")
        expected = set(random.Random(seed * 7919 + n).sample(tumour_barcodes, n))
        assert observed == expected
        sets.append(observed)
    overlaps = [len(p & q) for p, q in itertools.combinations(sets, 2)]
    print("subsets and overlaps", n, len(set.union(*sets)), overlaps)

for group, chr6 in (("PBMC_immune", "pbmc_cells"), ("tumor_cell", "tumour_cells")):
    b = barcodes(group)
    c = set((archive / "chr6_lohtest" / (chr6 + ".txt")).read_text().splitlines())
    print("HLA FASTQ vs chr6 annotation", group, len(b), len(c), len(b & c), len(b-c))

raw_umi = {}
for r in records(archive / "figures" / "per_allele_expression.tsv"):
    raw_umi[(r["group"], r["locus"], r["allele"])] = float(r["umi"])
for label in ("PBMC (immune)", "tumour cells", "tumour-infiltrating immune"):
    totals = [sum(x for (g, l, a), x in raw_umi.items() if (g,l) == (label, locus)) for locus in "ABC"]
    possible_n = [
        n for n in range(1, 15001)
        if all(math.isclose(v * n, round(v * n), rel_tol=0, abs_tol=1e-8) for v in totals)
    ]
    print("GEO raw HLA UMI averages, all possible integer denominators through 15000", label, totals, possible_n)
    if possible_n:
        print("GEO HLA gene UMI totals at first feasible denominator", [round(t * possible_n[0]) for t in totals])
for (group, locus, allele), tumour in raw_umi.items():
    if group == "tumour cells":
        immune = raw_umi["tumour-infiltrating immune", locus, allele]
        print("Fig. 5B tumor/tumor-immune raw ratio", allele, round(100 * tumour / immune, 6))

rows = {}
depth = archive / "chr6_lohtest_T" / "ad_pbmc_tumour.tsv"
with depth.open() as source:
    for line in source:
        position, ref, alt, pbmc, tumor = line.strip().split("\t")[:5]
        assert alt.split(",")[0] not in ("<*>", "*")
        p_ref, p_alt = (int(v) for v in pbmc.split(",")[:2])
        t_ref, t_alt = (int(v) for v in tumor.split(",")[:2])
        if p_ref + p_alt >= 20 and t_ref + t_alt >= 10:
            rows[int(position)] = (p_ref, p_alt, t_ref, t_alt)

regions = {}
genes = {}
for row in records(archive / "chr6_lohtest_T" / "snv_table.tsv"):
    counts = rows.pop(int(row["pos"]))
    assert counts == tuple(int(row[k]) for k in ("pbmc_ref", "pbmc_alt", "tum_ref", "tum_alt"))
    p_ref, p_alt, t_ref, t_alt = counts
    p_af, t_af = p_alt / (p_ref + p_alt), t_alt / (t_ref + t_alt)
    gene = row["gene"]
    region = row["region"]
    values = (p_af, t_af, min(p_af, 1 - p_af), min(t_af, 1 - t_af), t_af <= 0.1 or t_af >= 0.9)
    regions.setdefault(region, []).append(values)
    genes.setdefault(region, set()).update(g for g in gene.split(",") if g)
    if gene in {"HLA-A", "HLA-B", "HLA-C"}:
        regions.setdefault(gene, []).append(values)
assert not rows

for region, values in regions.items():
    n = len(values)
    print("Chr6 depth-based", region, n, "genes", len(genes.get(region, set())), "median minor fractions",
          *(round(statistics.median(v[i] for v in values), 6) for i in (2, 3)), "sites AF <= .1 or >= .9", sum(v[4] for v in values))
