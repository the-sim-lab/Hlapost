#!/usr/bin/env bash
# Run ONE tool on ONE input (one sample x one depth) and normalise its output.
# Usage: run_task.sh <tool> <set> <tag> <cond> <r1> [r2]
#   tool : a directory under tools/ providing run.sh and parse.py (see tools/README.md for the contract)
#   set  : input set name (e.g. geuvadis267, mage196) - only used for the output path
#   r2   : empty or "-" for single-end input
# Output: results/<tool>/<set>/<tag>/<cond>/{run.log,time.txt,calls.json}
# Prints one status line: <tool> <set> <tag> <cond> exit=<rc> wall=<s> rss_kb=<kb> calls=<ok|none>
set -uo pipefail
KIT=$(cd "$(dirname "$0")/.." && pwd)
tool=$1 set=$2 tag=$3 cond=$4 r1=$5 r2=${6:--}
T=${THREADS:-2}
d="$KIT/results/$tool/$set/$tag/$cond"
rm -rf "$d"; mkdir -p "$d/work"
source "$KIT/tools/$tool/tool.env"            # defines ENV (conda prefix) and any tool-specific paths
export PATH="$ENV/bin:$PATH" OMP_NUM_THREADS=1
( cd "$d/work" && /usr/bin/time -f "%e %M" -o "$d/time.txt" \
    bash "$KIT/tools/$tool/run.sh" "$r1" "$r2" "$d/work" "$T" ) > "$d/run.log" 2>&1
rc=$?
"$ENV/bin/python" -I "$KIT/tools/$tool/parse.py" "$d/work" > "$d/calls.json" 2>> "$d/run.log" || echo '{}' > "$d/calls.json"
[ "${KEEP_WORK:-0}" = 1 ] || find "$d/work" -type f \( -name "*.bam" -o -name "*.sam" -o -name "*.fq" -o -name "*.fastq" -o -name "*.fq.gz" -o -name "*.bt2" -o -name "*.ebwt" -o -name "*.p" \) -delete
calls=$(python3 -c "import json,sys; d=json.load(open(sys.argv[1])); print('ok' if any(d.get(l) for l in 'ABC') else 'none')" "$d/calls.json" 2>/dev/null || echo none)
read -r wall rss < <(tail -1 "$d/time.txt" 2>/dev/null | awk '{print $1, $2}')
echo "$tool $set $tag $cond exit=$rc wall=${wall:-NA} rss_kb=${rss:-NA} calls=$calls"
