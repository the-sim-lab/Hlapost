#!/usr/bin/env python3
"""Build per-locus HLA-A/B/C extraction FASTAs from an IPD-IMGT/HLA CDS FASTA.

For each two-field allele, keep the longest non-null sequence. Ties retain
the first sequence in input order.
"""
import argparse
import re
from collections import defaultdict
from pathlib import Path

LOCI = ["A", "B", "C"]

HEADER_RE = re.compile(r"^>HLA:(\S+)\s+(\S+)\*([\dA-Za-z:]+)\s")


def to_two_field(allele_suffix):
    parts = allele_suffix.split(":")
    return ":".join(parts[:2])


def parse_fasta(path):
    """Yield (imgt_id, locus, allele_suffix, sequence)."""
    header = None
    seq_chunks = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(seq_chunks)
                header = line
                seq_chunks = []
            else:
                seq_chunks.append(line)
        if header is not None:
            yield header, "".join(seq_chunks)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path, help="IPD-IMGT/HLA hla_nuc.fasta")
    parser.add_argument("--out-dir", required=True, type=Path)
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    per_locus_groups = {locus: defaultdict(list) for locus in LOCI}  # locus -> 2field -> [(len, full_allele, seq)]
    for header, seq in parse_fasta(args.input):
        m = HEADER_RE.match(header)
        if not m:
            continue
        _, locus, allele_suffix = m.groups()
        if locus not in LOCI:
            continue
        if allele_suffix.endswith("N"):
            continue  # null alleles excluded -- by definition never observed as protein/RNA product
        tf = to_two_field(allele_suffix)
        full_allele = f"{locus}*{allele_suffix}"
        per_locus_groups[locus][tf].append((len(seq), full_allele, seq))

    summary_lines = [
        "locus\tn_raw_sequences_seen\tn_2field_groups\tn_representative_sequences\tmean_length\tmin_length\tmax_length"
    ]
    for locus in LOCI:
        groups = per_locus_groups[locus]
        out_fa = args.out_dir / f"candidates_{locus}.fasta"
        lengths = []
        with open(out_fa, "w") as out:
            for tf, entries in sorted(groups.items()):
                entries.sort(key=lambda t: -t[0])  # longest first
                length, full_allele, seq = entries[0]
                lengths.append(length)
                out.write(f">{locus}*{tf}|repr={full_allele}\n")
                for i in range(0, len(seq), 70):
                    out.write(seq[i:i + 70] + "\n")
        summary_lines.append(
            f"{locus}\t-\t{len(groups)}\t{len(groups)}\t"
            f"{sum(lengths) / len(lengths):.1f}\t{min(lengths)}\t{max(lengths)}"
        )
        print(f"HLA-{locus}: {len(groups)} 2-field representative sequences written to {out_fa}")

    (args.out_dir / "reference_summary.tsv").write_text("\n".join(summary_lines) + "\n")


if __name__ == "__main__":
    main()
