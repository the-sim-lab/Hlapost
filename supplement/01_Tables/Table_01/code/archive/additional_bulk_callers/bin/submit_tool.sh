#!/usr/bin/env bash
# Submit one tool on one task list as a SLURM array.
# Usage: bin/submit_tool.sh <tool> <tasks/xxx.tsv> [CHUNK=100] [PAR=8] [THREADS=2] [MAXPAR=10] [MEM=96G]
#   CHUNK  runs per array task;  PAR x THREADS = CPUs per array task;  MAXPAR = array tasks at once.
# Example: bin/submit_tool.sh t1k tasks/geuvadis267_priority.tsv
set -euo pipefail
KIT=$(cd "$(dirname "$0")/.." && pwd)
tool=$1 tasks=$2; CHUNK=${CHUNK:-100}; PAR=${PAR:-8}; THREADS=${THREADS:-2}; MAXPAR=${MAXPAR:-10}; MEM=${MEM:-96G}
n=$(wc -l < "$KIT/$tasks")
last=$(( (n + CHUNK - 1) / CHUNK - 1 ))
mkdir -p "$KIT/logs"
TOOL=$tool TASKS=$tasks CHUNK=$CHUNK PAR=$PAR THREADS=$THREADS \
  sbatch --parsable --export=ALL --array=0-$last%$MAXPAR --cpus-per-task=$((PAR * THREADS)) --mem=$MEM \
         --job-name="hb_${tool}" "$KIT/bin/run_array.sh"
