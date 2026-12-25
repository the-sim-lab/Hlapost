#!/usr/bin/env bash
#SBATCH --job-name=gse205796
# Set the cluster-specific account locally.
# Set the cluster-specific qos locally.
#SBATCH --partition=hpg-default
#SBATCH --time=2-00:00:00
#SBATCH --cpus-per-task=24
#SBATCH --mem=120G
#SBATCH --output=/data/lab/data/research/sc_benchmark/logs/gse205796_%j.log
# Split by LCL, then run all methods (sc_run_tools.sh, sequentially per LCL) on every GSE205796 LCL.
set -uo pipefail
S=/data/lab/data/research/sc_benchmark
/data/lab/.conda/envs/bulk_benchmark/bin/python3 $S/scripts/gse205796_subsets.py || exit 1
for d in $S/results/GSE205796_*/; do
  s=$(basename $d)
  SLURM_JOB_ID=$SLURM_JOB_ID bash $S/scripts/sc_run_tools.sh $s "optitype arcashla hlapost_imp hlapost_v8" > $S/logs/gse205796_$s.log 2>&1
  echo "$s $(tail -1 $S/logs/gse205796_$s.log)"
done
echo ALL_DONE
