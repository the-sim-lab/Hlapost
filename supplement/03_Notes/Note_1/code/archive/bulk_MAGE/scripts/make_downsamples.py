#!/usr/bin/env python3
"""Subsample one sample's extracted HLA read pairs to fixed ABSOLUTE pair counts (single-cell-scale
levels), several seeds, in a single pass over the input. Subsampling is per read PAIR (same index
for R1 and R2), so mate pairing is preserved. Saved under results/downsample/reads/<tag>/ so every
method (OptiType, arcasHLA, ours later) is evaluated on byte-identical subsamples."""
import argparse
import gzip
import random
from pathlib import Path

ROOT = Path("/data/lab/data/research/bulk_graph_benchmark")


def read_records(path):
    with gzip.open(path, "rt") as fh:
        while True:
            rec = [fh.readline() for _ in range(4)]
            if not rec[0]:
                return
            yield "".join(rec)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", required=True)
    ap.add_argument("--levels", type=int, nargs="+", default=[20000, 5000, 2000, 1000, 500, 200, 100])
    ap.add_argument("--seeds", type=int, nargs="+", default=[1, 2])
    ap.add_argument("--out-root", default=str(ROOT / "results" / "downsample" / "reads"))
    args = ap.parse_args()

    r1 = ROOT / "data" / "hla_reads" / f"{args.sample}_R1.hla.fastq.gz"
    r2 = ROOT / "data" / "hla_reads" / f"{args.sample}_R2.hla.fastq.gz"
    n = sum(1 for _ in read_records(r1))
    out = Path(args.out_root) / args.sample.replace(":", "_")
    out.mkdir(parents=True, exist_ok=True)

    conds = {}
    for k in args.levels:
        if k >= n:
            continue
        for s in args.seeds:
            keep = set(random.Random(f"{args.sample}|{k}|{s}").sample(range(n), k))
            conds[f"n{k}_s{s}"] = keep
    handles = {c: (gzip.open(out / f"{c}_R1.fq.gz", "wt"), gzip.open(out / f"{c}_R2.fq.gz", "wt")) for c in conds}
    for i, (a, b) in enumerate(zip(read_records(r1), read_records(r2))):
        for c, keep in conds.items():
            if i in keep:
                handles[c][0].write(a)
                handles[c][1].write(b)
    for h1, h2 in handles.values():
        h1.close()
        h2.close()
    print(f"{args.sample}: {n} pairs -> {len(conds)} subsamples ({', '.join(sorted(conds))})")


if __name__ == "__main__":
    main()
