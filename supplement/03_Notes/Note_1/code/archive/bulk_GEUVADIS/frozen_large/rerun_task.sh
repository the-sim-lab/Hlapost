#!/usr/bin/env bash
#SBATCH --job-name=hla_fl_task_rerun
# Set the cluster-specific account locally.
# Set the cluster-specific qos locally.
#SBATCH --partition=hpg-default
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --output=/data/lab/data/research/bulk_graph_benchmark/logs/frozen_large_task_rerun_%j.log
# Technical retry of single tasks killed by memory (exit 137) in run_frozen_large_batch.sh, run alone
# with the identical run_task (copied verbatim below). Usage: sbatch rerun_task.sh "<tag> <cond> <tool>" ...
set -uo pipefail
ROOT=/data/lab/data/research/bulk_graph_benchmark
REPOS=/data/lab/data/research/repos
ENVS=/data/lab/.conda/envs
PY=$ENVS/bulk_benchmark/bin/python3
L=$ROOT/results/frozen_large
(cd "$ROOT" && md5sum -c results/hlapost_dev/FROZEN_v6.md5) || exit 1
run_task() {  # tag cond tool
    local tag="$1" cond="$2" tool="$3" r1 r2
    if [ "$cond" = full ]; then
        r1="$ROOT/data/hla_reads/${tag/E-MTAB-197_/E-MTAB-197:}_R1.hla.fastq.gz"; r2="${r1/_R1./_R2.}"
    else
        r1="$L/reads/$tag/${cond}_R1.fq.gz"; r2="$L/reads/$tag/${cond}_R2.fq.gz"
    fi
    local d="$L/runs/$tag/$cond/$tool" rc
    rm -rf "$d"; mkdir -p "$d"
    case $tool in
      arcashla)
        ( export PATH=$ENVS/baseline_arcashla/bin:$PATH; cd "$REPOS/arcashla" && \
          /usr/bin/time -f "%e %M" -o "$d/time.txt" ./arcasHLA genotype "$r1" "$r2" -g A,B,C -o "$d" -t 2 ) > "$d/run.log" 2>&1; rc=$? ;;
      optitype)
        zcat "$r1" > "$d/r1.fq"; zcat "$r2" > "$d/r2.fq"
        ( export PATH=$ENVS/baseline_optitype/bin:$PATH; \
          /usr/bin/time -f "%e %M" -o "$d/time.txt" optitype run -i "$d/r1.fq" -i "$d/r2.fq" --rna --solver glpk --threads 2 -o "$d" ) > "$d/run.log" 2>&1; rc=$?
        rm -f "$d/r1.fq" "$d/r2.fq" ;;
      hlapost)
        ( export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; \
          /usr/bin/time -f "%e %M" -o "$d/time.txt" "$PY" "$ROOT/scripts/hlapost_frozen_v6.py" --r1 "$r1" --r2 "$r2" --out "$d/result.json" ) > "$d/run.log" 2>&1; rc=$? ;;
    esac
    echo "$tag $cond $tool exit=$rc wall=$(cut -d' ' -f1 "$d/time.txt" 2>/dev/null)"
}
for t in "$@"; do run_task $t | sed 's/$/ (rerun '"$SLURM_JOB_ID"')/' >> "$L/status/task_status_rerun2.txt"; done
