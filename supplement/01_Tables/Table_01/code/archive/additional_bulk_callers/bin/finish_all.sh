#!/usr/bin/env bash
#SBATCH --job-name=hb_finish
# Set the cluster-specific account locally.
# Set the cluster-specific qos locally.
#SBATCH --partition=hpg-default
#SBATCH --time=4-00:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=240G
#SBATCH --output=/data/lab/data/HLA_tool_benchmark/logs/hb_finish_%j.log
# Runs after all tool arrays (afterany dependency): technical retry of failed runs of every tool (alone, 4 at a time,
# big memory), then scoring of all tools and the summary tables. Writes analysis/FINISH_DONE.txt at the end.
set -uo pipefail
KIT=${HB_KIT:-/data/lab/data/HLA_tool_benchmark}
cd "$KIT"
for t in $(ls results); do
  [ -d "tools/$t" ] || continue
  PAR=4 THREADS=2 bash bin/rerun_failed.sh "$t"
done
python3 analysis/score_tools.py all
${HB_PY:-python3} analysis/make_summary.py > analysis/make_summary.log 2>&1
for t in $(ls results); do
  echo "$t: $(cat results/$t/status/*.txt 2>/dev/null | awk '{print $5}' | sort | uniq -c | tr '\n' ' ')"
done > analysis/run_status_by_tool.txt
date > analysis/FINISH_DONE.txt
echo FINISH_DONE
