"""Summarize exon coverage of extracted HLA reads for one donor or cell population."""
import argparse
import csv
import json
from collections import Counter
from pathlib import Path
import re
import subprocess

PANEL = Path(__file__).resolve().parent / 'panel'


def summarize(reads, threads):
    lengths = json.loads((PANEL / 'panel.json').read_text())
    regions = {}
    for allele, parts in lengths.items():
        start = 0
        regions[allele] = []
        for name, length in parts.items():
            regions[allele].append((name, start, start + length))
            start += length

    counts = {key: Counter() for key in ('ALL', 'A', 'B', 'C')}
    # Map each read as single-end; for bulk the paper counted both mates as reads.
    for fastq in reads:
        with subprocess.Popen(['bwa', 'mem', '-t', str(threads), str(PANEL / 'panel.fa'),
                               str(fastq)], stdout=subprocess.PIPE, text=True) as proc:
            for line in proc.stdout:
                if line.startswith('@'):
                    continue
                _, flag, allele, pos, _, cigar, *_ = line.split('\t', 6)
                flag, pos = int(flag), int(pos) - 1
                if flag & (256 | 2048):
                    continue
                counts['ALL']['input'] += 1
                if flag & 4 or allele[0] not in 'ABC':
                    continue
                overlap = Counter()
                for n, op in re.findall(r'(\d+)([MIDNSHP=X])', cigar):
                    n = int(n)
                    if op in 'M=X':
                        for name, left, right in regions[allele]:
                            bases = min(right, pos + n) - max(left, pos)
                            if bases > 0:
                                overlap[name] += bases
                    if op in 'M=XDN':
                        pos += n
                e23 = overlap['E2'] + overlap['E3']
                for locus in ('ALL', allele[0]):
                    row = counts[locus]
                    row['mapped'] += 1
                    row['hit23'] += int(e23 > 0)
                    row['hit20'] += int(e23 >= 20)
                    for name, bases in overlap.items():
                        row[name] += bases / lengths[allele][name]
            if proc.wait():
                raise RuntimeError(f'BWA failed on {fastq}')
    return counts


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--sample', required=True)
    ap.add_argument('--reads', nargs='+', required=True, type=Path, help='Extracted cDNA or both bulk FASTQs')
    ap.add_argument('--out', required=True, type=Path, help='Coverage TSV')
    ap.add_argument('--threads', type=int, default=2)
    args = ap.parse_args()
    if len(args.reads) not in (1, 2) or args.threads < 1 or len(set(p.resolve() for p in args.reads)) != len(args.reads):
        ap.error('Specify one cDNA FASTQ or two distinct bulk FASTQs, and at least one thread.')
    counts = summarize(args.reads, args.threads)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open('w', newline='') as out:
        table = csv.writer(out, delimiter='\t')
        exons = [f'E{i}' for i in range(1, 9)]
        table.writerow(['sample', 'locus', 'input_reads', 'mapped_reads', 'exon23_reads',
                        'exon23_pct', 'exon23_at_least_20bp_reads',
                        *[f'{e}_depth_per_1000' for e in exons]])
        for locus, row in counts.items():
            n = row['mapped']
            table.writerow([args.sample, locus, row['input'] if locus == 'ALL' else '',
                            n, row['hit23'], 100 * row['hit23'] / n if n else '',
                            row['hit20'], *[1000 * row[e] / n if n else '' for e in exons]])


if __name__ == '__main__':
    main()
