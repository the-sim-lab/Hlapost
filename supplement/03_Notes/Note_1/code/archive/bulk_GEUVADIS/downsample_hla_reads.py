#!/usr/bin/env python3
"""
Step 14: downsample the SHARED HLA-extracted read pool (data/hla_reads/<sample>_R{1,2}.hla.fastq.gz)
-- not the raw FASTQ -- so every front-end method sees exactly the same subsampled reads at each
retention level (per the task's explicit instruction). Writes new virtual-sample-named files:
  data/hla_reads/<sample>__ds<pct>_seed<seed>_R{1,2}.hla.fastq.gz
which the existing per-method scripts can consume unmodified via --sample <sample>__ds<pct>_seed<seed>
(they only ever look up files by the --sample name pattern, so no core script needed to change).
Subsampling is by READ PAIR index (a single random draw per pair, applied identically to R1 and R2)
so mate-pairing is preserved.
"""
import argparse
import gzip
import random
from pathlib import Path

READS_DIR = Path("/data/lab/data/research/bulk_graph_benchmark/data/hla_reads")


def count_pairs(r1_path):
    n = 0
    with gzip.open(r1_path, "rt") as fh:
        for _ in fh:
            n += 1
    assert n % 4 == 0
    return n // 4


def write_subsample(in_path, out_path, keep_indices):
    with gzip.open(in_path, "rt") as fin, gzip.open(out_path, "wt") as fout:
        idx = 0
        while True:
            h = fin.readline()
            if not h:
                break
            s = fin.readline(); p = fin.readline(); q = fin.readline()
            if idx in keep_indices:
                fout.write(h); fout.write(s); fout.write(p); fout.write(q)
            idx += 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", required=True)
    ap.add_argument("--fraction", type=float, required=True)
    ap.add_argument("--seed", type=int, required=True)
    args = ap.parse_args()

    r1_in = READS_DIR / f"{args.sample}_R1.hla.fastq.gz"
    r2_in = READS_DIR / f"{args.sample}_R2.hla.fastq.gz"
    n_pairs = count_pairs(r1_in)
    n_keep = max(1, round(n_pairs * args.fraction))

    rng = random.Random(args.seed)
    keep_indices = set(rng.sample(range(n_pairs), n_keep))

    tag = f"{args.sample}__ds{args.fraction}_seed{args.seed}"
    r1_out = READS_DIR / f"{tag}_R1.hla.fastq.gz"
    r2_out = READS_DIR / f"{tag}_R2.hla.fastq.gz"
    write_subsample(r1_in, r1_out, keep_indices)
    write_subsample(r2_in, r2_out, keep_indices)
    print(f"{args.sample}: {n_pairs} HLA read pairs -> kept {n_keep} ({args.fraction:.1%}, seed={args.seed}) -> {tag}")


if __name__ == "__main__":
    main()
