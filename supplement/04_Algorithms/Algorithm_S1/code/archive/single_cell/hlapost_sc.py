#!/usr/bin/env python3
"""hlapost for single-end cDNA reads (10x scRNA-seq R2): FROZEN v11 wrapper (frozen_v11/, = the GSE205796-reported hlapost_imp) around
bulk_graph_benchmark/scripts/hlapost_v7.py. The cDNA read is passed as mate 1 and an empty mate 2,
so every read takes hlapost's existing "one mate has hits" path (no change to the model).
Usage: hlapost_sc.py --reads hla.fastq.gz --out result.json [--rare-k N]   (HLAPOST_* env as v7)"""
import itertools
import sys
from pathlib import Path

sys.path.insert(0, "/data/lab/data/research/sc_benchmark/frozen_v11")
import hlapost_v7 as H  # noqa: E402

_orig = H.B.read_fastq_seqs


def _reader(path):
    return itertools.repeat("") if path == "-none-" else _orig(path)


H.B.read_fastq_seqs = _reader
if __name__ == "__main__":
    argv = sys.argv[1:]
    i = argv.index("--reads")
    sys.argv = [sys.argv[0], "--r1", argv[i + 1], "--r2=-none-"] + argv[:i] + argv[i + 2:]
    H.main()
