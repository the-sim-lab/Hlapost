#!/usr/bin/env bash
#SBATCH --job-name=minervina
# Set the cluster-specific account locally.
# Set the cluster-specific qos locally.
#SBATCH --partition=hpg-default
#SBATCH --time=2-00:00:00
#SBATCH --cpus-per-task=24
#SBATCH --mem=120G
#SBATCH --output=/data/lab/data/research/sc_benchmark/logs/minervina2_%j.log
# Minervina 2022 (10x 5') test: all methods on every participant's cell subsets (results/MIN_*).
set -uo pipefail
S=/data/lab/data/research/sc_benchmark
for d in $S/results/MIN_*/; do
  s=$(basename "$d")
  SLURM_JOB_ID=$SLURM_JOB_ID bash $S/scripts/sc_run_tools.sh "$s" "${TOOLS:-optitype arcashla hlapost_imp hlapost_v10}" > "$S/logs/minervina2_$s.log" 2>&1
  echo "$s $(tail -1 "$S/logs/minervina2_$s.log")"
done
echo ALL_DONE
