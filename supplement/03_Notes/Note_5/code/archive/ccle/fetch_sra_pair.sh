#!/usr/bin/env bash
#SBATCH --job-name=sra_fetch
# Set the cluster-specific account locally.
# Set the cluster-specific qos locally.
#SBATCH --partition=hpg-default
#SBATCH --time=3-00:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=/data/lab/data/research/ccle/logs/sra_fetch_%j.log
# SRA (not ENA) download of paired 10x runs: prefetch + fasterq-dump --split-files -> <run>_1/_2.fastq.gz in data/fastq
set -euo pipefail
module load sra/3.2.1
O=${OUT:-/data/lab/data/research/sc_benchmark/data/fastq}; T=$O/sra_tmp_$SLURM_JOB_ID; mkdir -p $T
for r in "$@"; do
  prefetch --max-size 300G -O $T $r
  fasterq-dump --split-files -e 8 -t $T/tmp -O $T $T/$r/$r.sra
  for k in 1 2; do pigz -p 8 $T/${r}_$k.fastq && mv $T/${r}_$k.fastq.gz $O/; done
  rm -rf $T/$r $T/tmp; ls -la $O/${r}_*
done
echo FETCH_DONE
