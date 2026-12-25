#!/usr/bin/env bash
#SBATCH --job-name=trinity_run
# Set the cluster-specific account locally.
# Set the cluster-specific qos locally.
#SBATCH --partition=hpg-default
#SBATCH --time=2-00:00:00
#SBATCH --cpus-per-task=24
#SBATCH --mem=120G
#SBATCH --array=0-7%2
#SBATCH --output=/data/lab/data/research/sc_benchmark/logs/trinity_run_%A_%a.log
# GSE324622 test (TEST_PLAN_GSE324622.md): task k runs every 8th LCL (k, k+8, ...) through sc_run_tools.sh with
# the frozen hlapost (hlapost_f11), OptiType and arcasHLA. Step 0 (task 0 only, before anything else): build the
# per-LCL subsets if not yet built (other tasks wait for results/TRI_subsets.done).
set -uo pipefail
S=/data/lab/data/research/sc_benchmark; PY=/data/lab/.conda/envs/bulk_benchmark/bin/python3
if [ "$SLURM_ARRAY_TASK_ID" = 0 ] && [ ! -f $S/results/TRI_subsets.done ]; then
  $PY $S/scripts/trinity_subsets.py > $S/logs/trinity_subsets.log 2>&1 && touch $S/results/TRI_subsets.done
fi
while [ ! -f $S/results/TRI_subsets.done ]; do sleep 60; done
ls -d $S/results/TRI_*/ | sort | awk -v k=$SLURM_ARRAY_TASK_ID 'NR % 8 == k' | while read d; do
  s=$(basename $d)
  bash $S/scripts/sc_run_tools.sh $s "hlapost_f11 optitype arcashla" > $S/logs/trinity_run_$s.log 2>&1
  echo "$s $(tail -1 $S/logs/trinity_run_$s.log)"
done
echo RUN_DONE
