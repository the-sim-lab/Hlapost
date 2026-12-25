#!/usr/bin/env bash
#SBATCH --job-name=mage_frozen
# Set the cluster-specific account locally.
# Set the cluster-specific qos locally.
#SBATCH --partition=hpg-default
#SBATCH --time=2-00:00:00
#SBATCH --cpus-per-task=24
#SBATCH --mem=160G
#SBATCH --array=0-8%2
#SBATCH --output=/data/lab/data/research/bulk_graph_benchmark/logs/mage_frozen_%A_%a.log
# MAGE external validation (TEST_PLAN_MAGE.md): identical protocol to run_frozen_large_batch.sh, starting from the
# already extracted HLA reads (data/hla_reads/MAGE_<sample>_R1/R2.hla.fastq.gz; raw FASTQs were deleted after
# extraction). Per sample: make_downsamples.py (default levels, seeds 1,2) -> OptiType, arcasHLA, frozen hlapost v6
# on byte-identical inputs. Task i = samples i*22 .. i*22+21 of truth/mage_sbt_samples.tsv.
set -uo pipefail
ROOT=/data/lab/data/research/bulk_graph_benchmark
REPOS=/data/lab/data/research/repos
ENVS=/data/lab/.conda/envs
PY=$ENVS/bulk_benchmark/bin/python3
L=$ROOT/results/mage_test
BATCH=22
I=${SLURM_ARRAY_TASK_ID:-0}
mkdir -p "$L/runs" "$L/reads" "$L/status"
log() { echo "[$(date -Iseconds)] $*"; }
(cd "$ROOT" && md5sum -c results/hlapost_dev/FROZEN_v6.md5) || { log "FROZEN METHOD CHANGED - abort"; exit 1; }
mapfile -t TAGS < <(tail -n +2 "$ROOT/truth/mage_sbt_samples.tsv" | cut -f1 | sed -n "$((I * BATCH + 1)),$((I * BATCH + BATCH))p" | sed 's/^/MAGE_/')
[ ${#TAGS[@]} -gt 0 ] || { log "empty batch"; exit 0; }
for tag in "${TAGS[@]}"; do
  if [ -s "$ROOT/data/hla_reads/${tag}_R1.hla.fastq.gz" ] && [ -s "$ROOT/data/hla_reads/${tag}_R2.hla.fastq.gz" ]; then
    [ -d "$L/reads/$tag" ] || "$PY" "$ROOT/scripts/make_downsamples.py" --sample "$tag" --out-root "$L/reads" > "$L/status/$tag.subsample.log" 2>&1
    echo ok > "$L/status/$tag.prep"
  else
    echo NO_READS > "$L/status/$tag.prep"; log "no HLA reads for $tag"
  fi
done

run_task() {  # tag cond tool  (body identical to run_frozen_large_batch.sh except the reads root)
    local tag="$1" cond="$2" tool="$3" r1 r2
    if [ "$cond" = full ]; then
        r1="$ROOT/data/hla_reads/${tag}_R1.hla.fastq.gz"; r2="${r1/_R1./_R2.}"
    else
        r1="$L/reads/$tag/${cond}_R1.fq.gz"; r2="$L/reads/$tag/${cond}_R2.fq.gz"
    fi
    local d="$L/runs/$tag/$cond/$tool" rc
    rm -rf "$d"; mkdir -p "$d"
    case $tool in
      arcashla)
        ( export PATH=$ENVS/baseline_arcashla/bin:$PATH; cd "$REPOS/arcashla" && \
          /usr/bin/time -f "%e %M" -o "$d/time.txt" ./arcasHLA genotype "$r1" "$r2" -g A,B,C -o "$d" -t 2 ) > "$d/run.log" 2>&1; rc=$?
        rm -f "$d"/*.alignment.p ;;   # alignment cache only (storage)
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
export -f run_task; export ROOT L REPOS ENVS PY
: > "$L/status/tasks_$I.txt"
for tag in "${TAGS[@]}"; do
    [ "$(cat "$L/status/$tag.prep" 2>/dev/null)" = ok ] || continue
    for f in full $(ls "$L/reads/$tag/" | grep _R1.fq.gz | sed 's/_R1.fq.gz//'); do
        for tool in optitype arcashla hlapost; do echo "$tag $f $tool"; done
    done
done >> "$L/status/tasks_$I.txt"
log "$(wc -l < "$L/status/tasks_$I.txt") tasks"
grep " full optitype$" "$L/status/tasks_$I.txt" | xargs -P 6 -L 1 bash -c 'run_task "$0" "$1" "$2"' > "$L/status/task_status_$I.txt" 2>&1
grep -v " full optitype$" "$L/status/tasks_$I.txt" | grep -v " hlapost$" | xargs -P 12 -L 1 bash -c 'run_task "$0" "$1" "$2"' >> "$L/status/task_status_$I.txt" 2>&1
grep " hlapost$" "$L/status/tasks_$I.txt" | xargs -P 24 -L 1 bash -c 'run_task "$0" "$1" "$2"' >> "$L/status/task_status_$I.txt" 2>&1
log "batch $I done: $(grep -c 'exit=0' "$L/status/task_status_$I.txt") ok / $(wc -l < "$L/status/task_status_$I.txt")"
log "JOB_COMPLETE"
