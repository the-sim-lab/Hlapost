#!/usr/bin/env bash
# Step 8 (shared, fair HLA-read prefilter -- identical for every front-end method).
#
# Strategy: bwa mem (default, lenient local alignment) of the full paired-end FASTQ against the
# SAME frozen candidates_ABC.fasta reference every method scores against (references/REFERENCE.md).
# A read PAIR is kept if EITHER mate has any alignment (mapped flag) to the combined A/B/C
# reference -- this is a permissive membership test only ("is this read HLA-region-derived at
# all"), not an allele call; the actual allele-vs-allele discrimination is each method's own job
# downstream. Using the same tool/reference/threshold for extraction across all three methods
# keeps this stage from confounding the front-end comparison (methods/INTERFACE.md).
set -euo pipefail

ENV_BIN=/data/lab/.conda/envs/bulk_benchmark/bin
export PATH="$ENV_BIN:$PATH"

SAMPLE=$1        # e.g. NA12044
R1=$2             # path to full R1 fastq.gz
R2=$3             # path to full R2 fastq.gz
REF=/data/lab/data/research/bulk_graph_benchmark/references/candidates_ABC.fasta
OUTDIR=/data/lab/data/research/bulk_graph_benchmark/data/hla_reads
LOGDIR=/data/lab/data/research/bulk_graph_benchmark/logs
mkdir -p "$OUTDIR" "$LOGDIR"

SAM="$OUTDIR/${SAMPLE}.sam"
START=$(date +%s)

bwa mem -t 8 "$REF" "$R1" "$R2" > "$SAM" 2> "$LOGDIR/${SAMPLE}_bwa.log"

END_ALIGN=$(date +%s)

$ENV_BIN/python3 - "$SAMPLE" "$SAM" "$R1" "$R2" "$OUTDIR" "$LOGDIR" << 'PYEOF'
import sys, gzip, time
sample, sam_path, r1_path, r2_path, outdir, logdir = sys.argv[1:7]

hla_read_ids = set()
locus_counts = {"A": 0, "B": 0, "C": 0}
n_alignment_records = 0
with open(sam_path) as fh:
    for line in fh:
        if line.startswith("@"):
            continue
        n_alignment_records += 1
        fields = line.split("\t", 6)
        qname, flag, rname = fields[0], int(fields[1]), fields[2]
        if flag & 4:  # unmapped
            continue
        hla_read_ids.add(qname)
        locus = rname.split("*")[0] if "*" in rname else None
        if locus in locus_counts:
            locus_counts[locus] += 1

def filter_fastq(in_path, out_path, keep_ids):
    n_total = 0
    n_kept = 0
    with gzip.open(in_path, "rt") as fin, gzip.open(out_path, "wt") as fout:
        while True:
            h = fin.readline()
            if not h:
                break
            s = fin.readline(); p = fin.readline(); q = fin.readline()
            n_total += 1
            read_id = h[1:].split()[0].split("/")[0]
            if read_id in keep_ids:
                n_kept += 1
                fout.write(h); fout.write(s); fout.write(p); fout.write(q)
    return n_total, n_kept

t0 = time.time()
out_r1 = f"{outdir}/{sample}_R1.hla.fastq.gz"
out_r2 = f"{outdir}/{sample}_R2.hla.fastq.gz"
n_total_1, n_kept_1 = filter_fastq(r1_path, out_r1, hla_read_ids)
n_total_2, n_kept_2 = filter_fastq(r2_path, out_r2, hla_read_ids)
t1 = time.time()

assert n_total_1 == n_total_2, f"R1/R2 read count mismatch: {n_total_1} vs {n_total_2}"

frac = n_kept_1 / n_total_1 if n_total_1 else 0.0
with open(f"{logdir}/hla_extraction_stats.tsv", "a") as out:
    if out.tell() == 0:
        out.write("sample\ttotal_read_pairs\thla_read_pairs\tfraction_retained\tlocus_A_alignments\tlocus_B_alignments\tlocus_C_alignments\tfastq_filter_seconds\n")
    out.write(f"{sample}\t{n_total_1}\t{n_kept_1}\t{frac:.6f}\t{locus_counts['A']}\t{locus_counts['B']}\t{locus_counts['C']}\t{t1-t0:.1f}\n")

print(f"{sample}: {n_total_1} total pairs, {n_kept_1} HLA-related ({frac:.4%}), "
      f"locus alignments A={locus_counts['A']} B={locus_counts['B']} C={locus_counts['C']}")
PYEOF

END=$(date +%s)
echo "$(date -Iseconds) [$SAMPLE] bwa_align_seconds=$((END_ALIGN-START)) total_seconds=$((END-START))" >> "$LOGDIR/extract_hla_reads_runtime.log"

# SAM is large and only needed transiently; keep gzipped for now for any diagnostic reuse.
gzip -f "$SAM"
