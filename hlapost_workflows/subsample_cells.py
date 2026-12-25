"""Sample HLA-positive cells from the deduplicated cDNA FASTQ of one donor/library."""
import argparse
import gzip
from pathlib import Path
import random
import re
import tempfile

from .run_reads import fastq_records, open_input


def barcode(header):
    match = re.search(r'_([ACGTN]{16})_[ACGTN]{10}(?:[ACGTN]{2})?$', header.split()[0])
    if not match:
        raise ValueError(f'Expected a read ID ending in _BARCODE_UMI, got {header}')
    return match[1]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--reads', type=Path, required=True)
    p.add_argument('--cells', type=int, required=True)
    p.add_argument('--seed', type=int, default=1)
    p.add_argument('--out', type=Path, required=True, help='Output .fq.gz')
    args = p.parse_args()
    if args.out.suffix != '.gz' or args.out.resolve() == args.reads.resolve():
        p.error('Select a separate .gz output path.')
    with open_input(args.reads) as f:
        eligible = sorted({barcode(rec[0]) for rec in fastq_records(f)})
    if not 0 < args.cells <= len(eligible):
        p.error(f'Choose a cell count from 1 to {len(eligible)} for these reads.')
    kept = set(random.Random(args.seed * 1009 + args.cells).sample(eligible, args.cells))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.out.parent) as tmp:
        dest = Path(tmp) / 'subset.fq.gz'
        with open_input(args.reads) as source, gzip.open(dest, 'wt') as out:
            for rec in fastq_records(source):
                if barcode(rec[0]) in kept:
                    out.write('\n'.join(rec) + '\n')
        dest.replace(args.out)


if __name__ == '__main__':
    main()
