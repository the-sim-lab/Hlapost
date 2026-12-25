#!/usr/bin/env bash
# Technical retry of failed runs of one tool: every task line of tasks/<set>_priority.tsv whose latest status line is
# missing or has exit != 0 (except exit=3 = documented "unsupported input") is re-run alone, PAR at a time, with the
# identical run_task.sh. Status lines go to results/<tool>/status/rerun_<set>.txt (read last, so they override).
# Usage (inside a big-memory allocation): bin/rerun_failed.sh <tool> [PAR=4]
set -uo pipefail
KIT=$(cd "$(dirname "$0")/.." && pwd)
tool=$1; PAR=${PAR:-4}; export THREADS=${THREADS:-2}
for set in geuvadis267 mage196; do
  tasks="$KIT/tasks/${set}_priority.tsv"; st="$KIT/results/$tool/status/rerun_${set}.txt"
  todo=$(python3 - "$KIT/results/$tool/status" "$tasks" "$set" <<'EOF'
import sys, glob, os
sdir, tasks, set_name = sys.argv[1:]
last = {}
files = sorted(glob.glob(os.path.join(sdir, f"{set_name}_*.txt")), key=lambda f: ("rerun" in f, f))
files += [f for f in sorted(glob.glob(os.path.join(sdir, f"rerun_{set_name}.txt")))]
for f in files:
    for line in open(f):
        p = line.split()
        if len(p) >= 5 and p[4].startswith("exit="):
            last[(p[2], p[3])] = p[4][5:]
for line in open(tasks):
    s, tag, cond, r1, r2 = line.rstrip("\n").split("\t")
    rc = last.get((tag, cond))
    if rc is None or (rc not in ("0", "3")):
        print(line.rstrip("\n"))
EOF
)
  n=$(printf "%s" "$todo" | grep -c . || true)
  echo "[$(date -Iseconds)] $tool $set: $n runs to retry"
  [ "$n" -gt 0 ] || continue
  printf "%s\n" "$todo" | xargs -P "$PAR" -L 1 bash -c '"$0"/bin/run_task.sh "$1" "$2" "$3" "$4" "$5" "$6"' "$KIT" "$tool" >> "$st" 2>&1
done
