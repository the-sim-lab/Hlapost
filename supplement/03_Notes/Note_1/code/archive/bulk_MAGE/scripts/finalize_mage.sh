#!/usr/bin/env bash
#SBATCH --job-name=mage_finalize
# Set the cluster-specific account locally.
# Set the cluster-specific qos locally.
#SBATCH --partition=hpg-default
#SBATCH --time=4:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --output=/data/lab/data/research/bulk_graph_benchmark/logs/mage_finalize_%j.log
# After the OOM technical retries: final MAGE analysis (G primary, 2-field secondary, per TEST_PLAN_MAGE.md), then
# copy the per-run outputs (no temp .fq/.bam) and the final tables into data/HLA_MAGE for download.
set -uo pipefail
B=/data/lab/data/research/bulk_graph_benchmark
H=/data/lab/data/HLA_MAGE
L=$B/results/mage_test
PY=/data/lab/.conda/envs/bulk_benchmark/bin/python3
cd "$B"
echo "rerun status:"; cat "$L/status/task_status_rerun.txt"
for r in g 2field; do
  mkdir -p "$L/final_$r"
  $PY scripts/frozen_large/analyze_frozen_large.py --truth "$L/truth_mage_tagged.tsv" --runs "$L/runs" --out "$L/final_$r" --resolution $r > "$L/final_$r/stdout.txt" 2>&1
  echo "analysis $r exit=$?"
done
rsync -a --exclude='*.fq' --exclude='*.bam' "$L/runs" "$H/"
rsync -a "$L/final_g" "$L/final_2field" "$H/results/"
cp -a "$L/status" "$H/logs/typing_status"
cp -a "$B"/logs/mage_frozen_*.log "$B"/logs/mage_oom_rerun_*.log "$H/logs/" 2>/dev/null
grep -E "^  all " "$L/final_g/FINAL_summary.txt" | head -8
echo FINALIZE_DONE > "$H/FINALIZE_DONE.txt"; date >> "$H/FINALIZE_DONE.txt"
