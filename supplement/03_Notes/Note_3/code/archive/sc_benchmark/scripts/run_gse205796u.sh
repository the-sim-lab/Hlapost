#!/usr/bin/env bash
#SBATCH --job-name=gse205796u
# Set the cluster-specific account locally.
# Set the cluster-specific qos locally.
#SBATCH --partition=hpg-default
#SBATCH --time=3-00:00:00
#SBATCH --cpus-per-task=24
#SBATCH --mem=150G
#SBATCH --output=/data/lab/data/research/sc_benchmark/logs/gse205796u_%j.log
# v10 development on GSE205796 (LGC libraries) with UTR-inclusive extraction (candidates_ABC_utr3.fasta):
# split by LCL (same cells/subsamples as before), then all methods on identical inputs.
set -uo pipefail
S=/data/lab/data/research/sc_benchmark
LIBS=GSE205796_U1_utr3,GSE205796_U2_utr3 OUTPREFIX=GSE205796u /data/lab/.conda/envs/bulk_benchmark/bin/python3 $S/scripts/gse205796_subsets.py || exit 1
for d in $S/results/GSE205796u_*/; do
  s=$(basename $d)
  SLURM_JOB_ID=$SLURM_JOB_ID bash $S/scripts/sc_run_tools.sh $s "${TOOLS:-hlapost_v10 hlapost_imp optitype arcashla}" > $S/logs/gse205796u_$s.log 2>&1
  echo "$s $(tail -1 $S/logs/gse205796u_$s.log)"
done
echo ALL_DONE
