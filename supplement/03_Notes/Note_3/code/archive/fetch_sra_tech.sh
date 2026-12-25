#!/usr/bin/env bash
#SBATCH --job-name=sra_tech
# Set the cluster-specific account locally.
# Set the cluster-specific qos locally.
#SBATCH --partition=hpg-default
#SBATCH --time=2-00:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=/data/lab/data/research/sc_benchmark/logs/sra_tech_%j.log
# SRA download keeping technical reads (10x barcode/UMI and index reads): <run>_1.._N.fastq.gz in $OUT
set -euo pipefail
module load sra/3.2.1
OUT=${OUT:-/data/lab/data/research/sc_benchmark/data/test_fastq}; T=$OUT/sra_tmp_$SLURM_JOB_ID; mkdir -p $T
for r in "$@"; do
  prefetch --max-size 400G -O $T $r
  fasterq-dump --split-files --include-technical -e 8 -t $T/tmp -O $T $T/$r/$r.sra
  for f in $T/${r}_*.fastq; do pigz -p 8 $f; mv $f.gz $OUT/; done
  rm -rf $T/$r $T/tmp; ls -la $OUT/${r}_*
done
rmdir $T 2>/dev/null || true
echo FETCH_DONE
