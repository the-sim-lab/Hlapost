#!/usr/bin/env bash
#SBATCH --job-name=minervina
# Set the cluster-specific account locally.
# Set the cluster-specific qos locally.
#SBATCH --partition=hpg-default
#SBATCH --time=2-00:00:00
#SBATCH --cpus-per-task=24
#SBATCH --mem=120G
#SBATCH --output=/data/lab/data/research/sc_benchmark/logs/minervina_%j.log
# Split by LCL, then run all methods (sc_run_tools.sh, sequentially per LCL) on every GSE205796 LCL.
set -uo pipefail
S=/data/lab/data/research/sc_benchmark
/data/lab/.conda/envs/bulk_benchmark/bin/python3 $S/scripts/minervina_subsets.py > /dev/null || exit 1
for d in $S/results/MIN_*/; do
  s=$(basename $d)
  SLURM_JOB_ID=$SLURM_JOB_ID bash $S/scripts/sc_run_tools.sh $s "${TOOLS:-optitype arcashla}" > $S/logs/minervina_${s}_${TOOLSTAG:-x}.log 2>&1
  echo "$s $(tail -1 $S/logs/minervina_${s}_${TOOLSTAG:-x}.log)"
done
echo ALL_DONE
