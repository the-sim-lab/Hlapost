#!/usr/bin/env bash
#SBATCH --job-name=sc_tools
# Set the cluster-specific account locally.
# Set the cluster-specific qos locally.
#SBATCH --partition=hpg-default
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=24
#SBATCH --mem=120G
#SBATCH --output=/data/lab/data/research/sc_benchmark/logs/sc_tools_%x_%j.log
# Runs OptiType (single-end, --rna), arcasHLA (--single) and hlapost (scripts/hlapost_sc.py) on every
# condition file of results/<sample>/reads/ -- identical input file for every method.
# Output: results/<sample>/runs/<cond>/<tool>/ (+ time.txt "%e %M"), status in results/<sample>/task_status.txt
# Usage: sbatch -J <sample> sc_run_tools.sh <sample> [tools, default "optitype arcashla hlapost"]
set -uo pipefail
SAMPLE=$1; TOOLS=${2:-optitype arcashla hlapost}
ROOT=/data/lab/data/research/sc_benchmark
REPOS=/data/lab/data/research/repos
ENVS=/data/lab/.conda/envs
PY=$ENVS/bulk_benchmark/bin/python3
R=$ROOT/results/$SAMPLE
[ -f $R/subsets.tsv ] || $PY $ROOT/scripts/sc_make_subsets.py --sample $SAMPLE || exit 1
run_task() {  # cond tool
    local cond=$1 tool=$2 f=$R/reads/$1.fq.gz d=$R/runs/$1/$2 rc
    rm -rf "$d"; mkdir -p "$d"
    case $tool in
      arcashla)
        ( export PATH=$ENVS/baseline_arcashla/bin:$PATH; cd "$REPOS/arcashla" && \
          /usr/bin/time -f "%e %M" -o "$d/time.txt" ./arcasHLA genotype "$f" --single -g A,B,C -o "$d" -t 2 ) > "$d/run.log" 2>&1; rc=$? ;;
      optitype)
        zcat "$f" > "$d/r.fq"
        ( export PATH=$ENVS/baseline_optitype/bin:$PATH; \
          /usr/bin/time -f "%e %M" -o "$d/time.txt" optitype run -i "$d/r.fq" --rna --solver glpk --threads 2 -o "$d" ) > "$d/run.log" 2>&1; rc=$?
        rm -f "$d/r.fq" ;;
      hlapost_v9)    # v9 dev: imputation + member (3/4-field subtype) refinement, fixed error model
        ( export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 HLAPOST_IMPUTE_PARTIAL=1 HLAPOST_MEMBERS=1; \
          /usr/bin/time -f "%e %M" -o "$d/time.txt" $PY $ROOT/scripts/hlapost_sc.py --reads "$f" --out "$d/result.json" ) > "$d/run.log" 2>&1; rc=$? ;;
      hlapost_v8)    # v8 dev: imputation + per-sample learned (e, EPS)
        ( export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 HLAPOST_IMPUTE_PARTIAL=1 HLAPOST_LEARN=1; \
          /usr/bin/time -f "%e %M" -o "$d/time.txt" $PY $ROOT/scripts/hlapost_sc.py --reads "$f" --out "$d/result.json" ) > "$d/run.log" 2>&1; rc=$? ;;
      hlapost_v10)   # v10 dev: CDS + 3'UTR candidate rows, partial-allele imputation, fixed error model
        ( export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 HLAPOST_GLEVEL=1 HLAPOST_IMPUTE_PARTIAL=1; \
          /usr/bin/time -f "%e %M" -o "$d/time.txt" $PY $ROOT/scripts/hlapost_sc10.py --reads "$f" --out "$d/result.json" ) > "$d/run.log" 2>&1; rc=$? ;;
      hlapost_v10m)  # v11 candidate UM (DEV_PLAN_v11.md): v10 (UTR rows, locus-level UTR mask) + member refinement
        ( export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 HLAPOST_GLEVEL=1 HLAPOST_IMPUTE_PARTIAL=1 HLAPOST_MEMBERS=1; \
          /usr/bin/time -f "%e %M" -o "$d/time.txt" $PY $ROOT/scripts/hlapost_sc10.py --reads "$f" --out "$d/result.json" ) > "$d/run.log" 2>&1; rc=$? ;;
      hlapost_f11)   # FROZEN v11 (FROZEN_v11.md): hlapost_imp from the pinned copy in frozen_v11/
        ( export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 HLAPOST_IMPUTE_PARTIAL=1; \
          /usr/bin/time -f "%e %M" -o "$d/time.txt" $PY $ROOT/frozen_v11/hlapost_sc.py --reads "$f" --out "$d/result.json" ) > "$d/run.log" 2>&1; rc=$? ;;
      hlapost_f12)   # pre-declared SECONDARY v12 (FROZEN_v11.md): frozen_v12/ = hlapost_imp + member refinement
        ( export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 HLAPOST_IMPUTE_PARTIAL=1 HLAPOST_MEMBERS=1; \
          /usr/bin/time -f "%e %M" -o "$d/time.txt" $PY $ROOT/frozen_v12/hlapost_sc.py --reads "$f" --out "$d/result.json" ) > "$d/run.log" 2>&1; rc=$? ;;
      hlapost_imp)   # v7 dev variant: partial-only rare alleles imputed (HLAPOST_IMPUTE_PARTIAL=1)
        ( export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 HLAPOST_IMPUTE_PARTIAL=1; \
          /usr/bin/time -f "%e %M" -o "$d/time.txt" $PY $ROOT/scripts/hlapost_sc.py --reads "$f" --out "$d/result.json" ) > "$d/run.log" 2>&1; rc=$? ;;
      hlapost)
        ( export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; \
          /usr/bin/time -f "%e %M" -o "$d/time.txt" $PY $ROOT/scripts/hlapost_sc.py --reads "$f" --out "$d/result.json" ) > "$d/run.log" 2>&1; rc=$? ;;
    esac
    echo "$SAMPLE $cond $tool exit=$rc wall=$(cut -d' ' -f1 "$d/time.txt" 2>/dev/null)"
}
export -f run_task; export R ROOT REPOS ENVS PY SAMPLE
for f in $R/reads/*.fq.gz; do c=$(basename $f .fq.gz); for t in $TOOLS; do echo "$c $t"; done; done > $R/tasks.txt
: > /dev/null  # tasks of this call only
# biggest inputs (all cells) first, at most 4 OptiType of those at once (memory)
grep "^all_" $R/tasks.txt | xargs -P 4 -L 1 bash -c 'run_task "$0" "$1"' >> $R/task_status.txt 2>&1
grep -v "^all_" $R/tasks.txt | xargs -P 12 -L 1 bash -c 'run_task "$0" "$1"' >> $R/task_status.txt 2>&1
echo "done: $(grep -c exit=0 $R/task_status.txt) / $(wc -l < $R/task_status.txt)"
