#!/usr/bin/env python3
"""In-silico mixtures with KNOWN allelic fraction beta (validation of the separate beta path).

For a locus L, take two individuals X, Y that are both HOMOZYGOUS at L for different alleles a != b
(different IMGT G groups): truth homozygous AND frozen hlapost full-depth call homozygous for the same
allele (QC). Mixing f*N read pairs of X with (1-f)*N of Y gives a synthetic heterozygote a/b whose
true beta (share of L-assigned reads coming from allele a) is
    beta = f r_X / (f r_X + (1-f) r_Y),   r_. = L-assigned pairs / extracted pairs at full depth,
so f is chosen to hit each target beta. Source reads = the shared extracted HLA reads of the large
holdout (75/76bp). Output: results/beta_sim/reads/<mix>/<cond>_R{1,2}.fq.gz + manifest.tsv."""
import csv
import gzip
import json
import random
import zlib
import sys
from pathlib import Path

ROOT = Path("/data/lab/data/research/bulk_graph_benchmark")
sys.path.insert(0, str(ROOT / "scripts/frozen_large"))
from analyze_frozen_large import g_groups  # noqa: E402

PAIRS_PER_LOCUS = 15
DEPTHS = [200, 1000, 5000, 20000]
BETAS = [0.02, 0.05, 0.1, 0.2, 0.35, 0.5]
SEEDS = [1, 2]
OUT = ROOT / "results/beta_sim"

homo = {l: [] for l in "ABC"}
for t in csv.DictReader(open(ROOT / "truth/large_holdout_samples.tsv"), delimiter="\t"):
    s = t["sample_id"]
    res = json.load(open(ROOT / f"results/frozen_large/runs/{s}/full/hlapost/result.json"))
    for l in "ABC":
        h = [set(x.strip().split("/")) for x in t[f"HLA-{l}_truth"].split(";")]
        c = res[l]["call"]
        if h[0] & h[1] and c[0] == c[1] and c[0] in (h[0] & h[1]):
            homo[l].append(dict(sample=s, allele=c[0], r=res[l]["n_reads"] / res["n_pairs"], n_pairs=res["n_pairs"]))
rng = random.Random(20261015)
mixes = []
for l in "ABC":
    cand = [(x, y) for i, x in enumerate(homo[l]) for y in homo[l][i + 1:]
            if x["allele"] != y["allele"] and not (g_groups(x["allele"]) & g_groups(y["allele"]))]
    rng.shuffle(cand)
    used = set()
    for x, y in cand:                       # each individual at most once per locus
        if x["sample"] in used or y["sample"] in used:
            continue
        used |= {x["sample"], y["sample"]}
        mixes.append((l, x, y))
        if sum(m[0] == l for m in mixes) == PAIRS_PER_LOCUS:
            break
    print(l, f"{len(homo[l])} QC-passed homozygotes, {sum(m[0] == l for m in mixes)} mixtures", flush=True)


def load(s):
    rr = []
    for k in ("R1", "R2"):
        with gzip.open(ROOT / f"data/hla_reads/{s}_{k}.hla.fastq.gz", "rt") as fh:
            lines = fh.readlines()
        rr.append([lines[i:i + 4] for i in range(0, len(lines), 4)])
    return list(zip(*rr))


man = open(OUT / "manifest.tsv", "w")
man.write("mix\tlocus\tX\tY\tallele_a\tallele_b\tdepth\tbeta_target\tseed\tn_from_X\tn_from_Y\tbeta_true\tcond\n")
for l, x, y in mixes:
    mid = f"{l}_{x['sample']}_{y['sample']}"
    RX, RY = load(x["sample"]), load(y["sample"])
    d = OUT / "reads" / mid
    d.mkdir(parents=True, exist_ok=True)
    for N in DEPTHS:
        for bt in BETAS:
            f = bt * y["r"] / (bt * y["r"] + (1 - bt) * x["r"])
            nx = max(1, round(f * N))
            ny = N - nx
            btrue = nx * x["r"] / (nx * x["r"] + ny * y["r"])
            for seed in SEEDS:
                r = random.Random(zlib.crc32(f"{mid}|{N}|{bt}|{seed}".encode()))
                pick = r.sample(RX, nx) + r.sample(RY, ny)
                r.shuffle(pick)
                cond = f"n{N}_b{bt}_s{seed}"
                for k in (0, 1):
                    with gzip.open(d / f"{cond}_R{k + 1}.fq.gz", "wt", compresslevel=3) as fh:
                        fh.writelines(line for p in pick for line in p[k])
                man.write(f"{mid}\t{l}\t{x['sample']}\t{y['sample']}\t{x['allele']}\t{y['allele']}\t{N}\t{bt}\t{seed}\t{nx}\t{ny}\t{btrue:.5f}\t{cond}\n")
    print("done", mid, flush=True)
man.close()
