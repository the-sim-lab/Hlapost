#!/usr/bin/env bash
#SBATCH --job-name=sc_extract
# Set the cluster-specific account locally.
# Set the cluster-specific qos locally.
#SBATCH --partition=hpg-default
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=24
#SBATCH --mem=48G
#SBATCH --output=/data/lab/data/research/sc_benchmark/logs/sc_extract_%x_%j.log
# Shared, method-agnostic HLA read extraction for 10x 3' scRNA-seq (same reference and bwa mem
# membership rule as bulk scripts/extract_hla_reads.sh, applied to the cDNA read R2 only).
# R1 = cell barcode (16) + UMI (10) [+ polyT]; R2 = cDNA. Output (data/hla_reads/<sample>.*):
#   hla.fastq.gz   HLA-candidate cDNA reads, read name = <read id>_<CB>_<UMI>
#   cb_counts.tsv.gz  total reads per cell barcode (all reads; for cell calling)
#   timing.txt     wall seconds of the bwa stage and of the barcode/filter stage
# Usage: sbatch -J <sample> sc_extract.sh <sample> <R1.fastq.gz> <R2.fastq.gz>
set -euo pipefail
SAMPLE=$1; R1=$2; R2=$3
ROOT=/data/lab/data/research/sc_benchmark
REF=${REF:-/data/lab/data/research/bulk_graph_benchmark/references/candidates_ABC.fasta}
ENV=/data/lab/.conda/envs/bulk_benchmark/bin
O=$ROOT/data/hla_reads/$SAMPLE; mkdir -p "$(dirname $O)"
T0=$(date +%s)
pigz -dc -p 4 "$R2" | $ENV/bwa mem -t 20 -v 1 "$REF" - 2> $O.bwa.log | $ENV/samtools view -F 2308 - | cut -f1 | uniq > $O.ids
T1=$(date +%s)
$ENV/python3 - "$R1" "$R2" "$O" << 'PYEOF'
import sys, gzip, subprocess, collections
r1, r2, o = sys.argv[1:4]
import os
UL = int(os.environ.get("UMI_LEN", "10"))   # 10x v2: 10, v3/v3.1: 12
ids = open(o + ".ids")
want = ids.readline().strip()
p1 = subprocess.Popen(["pigz", "-dc", "-p", "2", r1], stdout=subprocess.PIPE, bufsize=1 << 22)
p2 = subprocess.Popen(["pigz", "-dc", "-p", "2", r2], stdout=subprocess.PIPE, bufsize=1 << 22)
f1, f2 = p1.stdout, p2.stdout
cb = collections.Counter()
out = gzip.open(o + ".hla.fastq.gz", "wt", compresslevel=4)
n = k = 0
while True:
    h1 = f1.readline()
    if not h1:
        break
    s1 = f1.readline(); f1.readline(); f1.readline()
    h2 = f2.readline(); s2 = f2.readline(); f2.readline(); q2 = f2.readline()
    n += 1
    bc, umi = s1[:16].decode(), s1[16:16 + UL].decode()
    cb[bc] += 1
    rid = h2[1:].split()[0].decode()
    if rid == want:
        out.write(f"@{rid}_{bc}_{umi}\n{s2.decode()}+\n{q2.decode()}")
        k += 1
        want = ids.readline().strip()
out.close()
with gzip.open(o + ".cb_counts.tsv.gz", "wt") as fh:
    for b, c in cb.most_common():
        fh.write(f"{b}\t{c}\n")
print(f"{o}: {n} reads, {k} HLA-candidate reads ({100 * k / max(n, 1):.3f}%), {len(cb)} barcodes", flush=True)
PYEOF
T2=$(date +%s)
echo -e "bwa_s\t$((T1-T0))\nbarcode_filter_s\t$((T2-T1))\ntotal_s\t$((T2-T0))" > $O.timing.txt
rm -f $O.ids
cat $O.timing.txt
