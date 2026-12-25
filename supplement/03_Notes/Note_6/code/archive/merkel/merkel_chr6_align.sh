#!/usr/bin/env bash
#SBATCH --job-name=mcc_chr6
# Set the cluster-specific account locally.
# Set the cluster-specific qos locally.
#SBATCH --partition=hpg-default
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=24
#SBATCH --mem=64G
#SBATCH --output=/data/lab/data/research/sc_benchmark/logs/mcc_chr6_%A_%a.log
# Merkel 6p LOH test, step 1: genome alignment (HISAT2, GRCh38 Ensembl r81 index) of the cDNA read with
# CB/UMI carried in the read name; keep unique (MAPQ 60) primary alignments on chromosome 6 only.
set -euo pipefail
module load hisat2/2.2.1
ST=/data/lab/.conda/envs/bulk_benchmark/bin/samtools
S=/data/lab/data/research/sc_benchmark; M=$S/data/merkel
RUNS=(SRR7692286 SRR7692287 SRR7692288 SRR7692289); r=${RUNS[$SLURM_ARRAY_TASK_ID]}
O=$S/results/MCC/chr6/$r
/data/lab/.conda/envs/bulk_benchmark/bin/python3 - $M/${r}_2.fastq.gz $M/${r}_3.fastq.gz <<'PY' | \
  hisat2-align-s -p 20 --no-unal -x /data/reference/hisat2/grch38/genome -U - 2> $O.hisat2.log | \
  $ST view -u -q 60 -F 2308 -e 'rname=="6"' - 2>>$O.err | $ST sort -@4 -m 2G -o $O.chr6.bam - 2>>$O.err
import sys, subprocess
p1 = subprocess.Popen(["pigz", "-dc", sys.argv[1]], stdout=subprocess.PIPE, bufsize=1 << 22)
p2 = subprocess.Popen(["pigz", "-dc", sys.argv[2]], stdout=subprocess.PIPE, bufsize=1 << 22)
w = sys.stdout.buffer.write
f1, f2 = p1.stdout, p2.stdout
n = 0
while True:
    h1 = f1.readline()
    if not h1:
        break
    s1 = f1.readline(); f1.readline(); f1.readline()
    h2 = f2.readline(); s2 = f2.readline(); f2.readline(); q2 = f2.readline()
    n += 1
    w(b"@" + str(n).encode() + b"_" + s1[:16] + b"_" + s1[16:26] + b"\n" + s2 + b"+\n" + q2)
PY
$ST index $O.chr6.bam 2>>$O.err
echo "$r chr6 reads: $($ST view -c $O.chr6.bam 2>/dev/null)"
