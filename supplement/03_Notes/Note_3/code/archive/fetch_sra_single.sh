#!/usr/bin/env bash
#SBATCH --job-name=sra_single
# Set the cluster-specific account locally.
# Set the cluster-specific qos locally.
#SBATCH --partition=hpg-default
#SBATCH --time=3-00:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=/data/lab/data/research/sc_benchmark/logs/sra_single_%j.log
# SRA download of runs whose SRA copy holds a single (cDNA) read per spot -> <run>.fastq.gz in $OUT
set -euo pipefail
module load sra/3.2.1
OUT=${OUT:?}; T=$OUT/sra_tmp_$SLURM_JOB_ID; mkdir -p $T
for r in "$@"; do
  [ -s $OUT/$r.fastq.gz ] && continue
  prefetch --max-size 400G -O $T $r
  fasterq-dump --concatenate-reads --include-technical -e 8 -t $T/tmp -O $T $T/$r/$r.sra
  pigz -p 8 $T/$r*.fastq && mv $T/$r*.fastq.gz $OUT/ && rm -rf $T/$r $T/tmp && ls -la $OUT/$r*
done
rmdir $T 2>/dev/null || true
echo FETCH_DONE
