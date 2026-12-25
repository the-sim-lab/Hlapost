#!/usr/bin/env bash
#SBATCH --job-name=hb_tool
# Set the cluster-specific account locally.
# Set the cluster-specific qos locally.
#SBATCH --partition=hpg-default
#SBATCH --time=2-00:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --output=/data/lab/data/HLA_tool_benchmark/logs/%x_%A_%a.log
# Array runner: each array task takes a chunk of CHUNK lines of TASKS and runs them PAR at a time,
# each with THREADS threads (PAR x THREADS should equal --cpus-per-task).
# Usage: TOOL=t1k TASKS=tasks/geuvadis267_priority.tsv CHUNK=100 PAR=8 THREADS=2 \
#        sbatch --array=0-N%K --job-name=hb_t1k bin/run_array.sh
# Status lines go to results/<tool>/status/<tasks-name>_<arrayid>.txt (one line per run).
set -uo pipefail
KIT=${HB_KIT:-/data/lab/data/HLA_tool_benchmark}
: "${TOOL:?}" "${TASKS:?}"; CHUNK=${CHUNK:-100}; PAR=${PAR:-8}; export THREADS=${THREADS:-2}
I=${SLURM_ARRAY_TASK_ID:-0}
mkdir -p "$KIT/results/$TOOL/status"
st="$KIT/results/$TOOL/status/$(basename "${TASKS%.tsv}")_$I.txt"
sed -n "$((I * CHUNK + 1)),$((I * CHUNK + CHUNK))p" "$KIT/$TASKS" |
  xargs -P "$PAR" -L 1 bash -c '"$0"/bin/run_task.sh "$1" "$2" "$3" "$4" "$5" "$6"' "$KIT" "$TOOL" >> "$st" 2>&1
echo "chunk $I done: $(grep -c 'exit=0' "$st") exit=0 / $(wc -l < "$st") runs"
