#!/usr/bin/env bash
#SBATCH --job-name=mage_oom_rerun
# Set the cluster-specific account locally.
# Set the cluster-specific qos locally.
#SBATCH --partition=hpg-default
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --output=/data/lab/data/research/bulk_graph_benchmark/logs/mage_oom_rerun_%A_%a.log
# Technical retry of MAGE tasks killed by memory (exit 137; all were full-depth OptiType running 6-way parallel
# under a 160G batch allocation). Same procedure as scripts/frozen_large/rerun_task.sh for the 267 test: the
# identical run_task from run_mage_frozen.sh, one task alone per allocation. Array index = line of oom_rerun_list.txt.
set -uo pipefail
ROOT=/data/lab/data/research/bulk_graph_benchmark
REPOS=/data/lab/data/research/repos
ENVS=/data/lab/.conda/envs
PY=$ENVS/bulk_benchmark/bin/python3
L=$ROOT/results/mage_test
(cd "$ROOT" && md5sum -c results/hlapost_dev/FROZEN_v6.md5) || exit 1
eval "$(sed -n '/^run_task() {/,/^}/p' "$ROOT/scripts/mage/run_mage_frozen.sh")"
T=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$L/status/oom_rerun_list.txt")
run_task $T | sed 's/$/ (rerun '"$SLURM_JOB_ID"')/' >> "$L/status/task_status_rerun.txt"
