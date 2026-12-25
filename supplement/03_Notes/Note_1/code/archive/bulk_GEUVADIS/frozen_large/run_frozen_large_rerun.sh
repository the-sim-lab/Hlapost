#!/usr/bin/env bash
#SBATCH --job-name=hla_fl_rerun
# Set the cluster-specific account locally.
# Set the cluster-specific qos locally.
#SBATCH --partition=hpg-default
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=24
#SBATCH --mem=160G
#SBATCH --output=/data/lab/data/research/bulk_graph_benchmark/logs/frozen_large_rerun_%j.log
# Large-scale frozen holdout evaluation, one array task = one batch of individuals from
# truth/large_holdout_samples.tsv (one run per individual, lowest run accession; see cohort_audit.tsv).
# Per sample: download + md5 -> extract_hla_reads.sh (identical prefilter) -> delete raw FASTQ ->
# make_downsamples.py (same levels and seeds 1,2 as every earlier set) -> OptiType, arcasHLA, frozen hlapost v6
# on byte-identical inputs. NO method or parameter changes: hlapost_frozen_v6 md5 is checked first.
# Usage: sbatch --array=0-10%4 run_frozen_large_batch.sh     (BATCH=24 samples per task)
set -uo pipefail
ROOT=/data/lab/data/research/bulk_graph_benchmark
REPOS=/data/lab/data/research/repos
ENVS=/data/lab/.conda/envs
PY=$ENVS/bulk_benchmark/bin/python3
TSV=$ROOT/truth/large_holdout_rerun_HG00269.tsv   # technical retry: ENA download failed in batch 3
L=$ROOT/results/frozen_large
FQ=$ROOT/data/fastq_frozen_large
BATCH=${BATCH:-24}
I=${SLURM_ARRAY_TASK_ID:-0}
mkdir -p "$L/runs" "$L/reads" "$L/status" "$FQ"
log() { echo "[$(date -Iseconds)] $*"; }
log "batch $I on $(hostname), $(nproc) cpus"
(cd "$ROOT" && md5sum -c results/hlapost_dev/FROZEN_v6.md5) || { log "FROZEN METHOD CHANGED - abort"; exit 1; }
mapfile -t ROWS < <(tail -n +2 "$TSV" | sed -n "$((I * BATCH + 1)),$((I * BATCH + BATCH))p")
[ ${#ROWS[@]} -gt 0 ] || { log "empty batch"; exit 0; }

fetch() {  # url md5 -> file in $FQ
    local u="$1" m="$2" f="$FQ/$(basename "$1")"
    for attempt in 1 2 3 4; do
        [ -s "$f" ] && [ "$(md5sum "$f" | cut -d' ' -f1)" = "$m" ] && return 0
        rm -f "$f"; wget -q -O "$f" "https://$u" || wget -q -O "$f" "ftp://$u"
    done
    [ "$(md5sum "$f" | cut -d' ' -f1)" = "$m" ]
}
prep_one() {  # one TSV row
    IFS=$'\t' read -r s ds run rl pop ta tb tc ftp bytes md5 rc <<< "$1"
    local st="$L/status/${s//:/_}.prep"
    [ -s "$ROOT/data/hla_reads/${s}_R2.hla.fastq.gz" ] && [ -d "$L/reads/${s//:/_}" ] && { echo ok > "$st"; return; }
    IFS=';' read -ra U <<< "$ftp"; IFS=';' read -ra M <<< "$md5"
    fetch "${U[0]}" "${M[0]}" && fetch "${U[1]}" "${M[1]}" || { echo "DOWNLOAD_OR_MD5_FAILED" > "$st"; log "FAIL download $s"; return; }
    "$ROOT/scripts/extract_hla_reads.sh" "$s" "$FQ/$(basename "${U[0]}")" "$FQ/$(basename "${U[1]}")" > "$L/status/${s//:/_}.extract.log" 2>&1 \
        || { echo "EXTRACTION_FAILED" > "$st"; log "FAIL extract $s"; return; }
    rm -f "$ROOT/data/hla_reads/${s}.sam" "$ROOT/data/hla_reads/${s}.sam.gz" "$FQ/$(basename "${U[0]}")" "$FQ/$(basename "${U[1]}")"
    "$PY" "$ROOT/scripts/make_downsamples.py" --sample "$s" --out-root "$L/reads" > "$L/status/${s//:/_}.subsample.log" 2>&1
    echo ok > "$st"; log "PREP ok $s"
}
export -f fetch prep_one log; export ROOT L FQ PY
for row in "${ROWS[@]}"; do
    while [ "$(jobs -rp | wc -l)" -ge 3 ]; do sleep 15; done      # 3 x bwa -t 8
    prep_one "$row" &
    sleep 2
done
wait
log "prep finished: $(cat $L/status/*.prep 2>/dev/null | grep -c '^ok$') ok (all batches)"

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
export -f run_task; export REPOS ENVS
: > "$L/status/tasks_rerun1.txt"
for row in "${ROWS[@]}"; do
    s=$(cut -f1 <<< "$row"); tag=${s//:/_}
    [ "$(cat "$L/status/$tag.prep" 2>/dev/null)" = ok ] || continue
    for f in full $(ls "$L/reads/$tag/" | grep _R1.fq.gz | sed 's/_R1.fq.gz//'); do
        for tool in optitype arcashla hlapost; do echo "$tag $f $tool"; done
    done
done >> "$L/status/tasks_rerun1.txt"
log "$(wc -l < "$L/status/tasks_rerun1.txt") tasks"
# full-depth OptiType needs up to ~22 GB each: at most 6 at once (the test-C job OOM'd with 12)
grep " full optitype$" "$L/status/tasks_rerun1.txt" | xargs -P 6 -L 1 bash -c 'run_task "$0" "$1" "$2"' > "$L/status/task_status_rerun1.txt" 2>&1
grep -v " full optitype$" "$L/status/tasks_rerun1.txt" | grep -v " hlapost$" | xargs -P 12 -L 1 bash -c 'run_task "$0" "$1" "$2"' >> "$L/status/task_status_rerun1.txt" 2>&1
grep " hlapost$" "$L/status/tasks_rerun1.txt" | xargs -P 24 -L 1 bash -c 'run_task "$0" "$1" "$2"' >> "$L/status/task_status_rerun1.txt" 2>&1
log "batch $I done: $(grep -c 'exit=0' "$L/status/task_status_rerun1.txt") ok / $(wc -l < "$L/status/task_status_rerun1.txt")"
log "JOB_COMPLETE"
