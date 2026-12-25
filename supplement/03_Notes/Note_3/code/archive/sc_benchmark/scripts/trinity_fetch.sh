#!/usr/bin/env bash
#SBATCH --job-name=trinity_fetch
# Set the cluster-specific account locally.
# Set the cluster-specific qos locally.
#SBATCH --partition=hpg-default
#SBATCH --time=1-00:00:00
#SBATCH --cpus-per-task=24
#SBATCH --mem=48G
#SBATCH --array=1-4%2
#SBATCH --output=/data/lab/data/research/sc_benchmark/logs/trinity_fetch_%A_%a.log
# GSE324622 (Ko lab scHH "Trinity": 384 1000G LCLs pooled, 10x 3' v3.1, uninfected; 4 libraries DCK-sc39..42).
# ENA has no files; the submitted FASTQs are on the SRA original-file bucket. Task i: download R1 (16 bp CB +
# 12 bp UMI) and R2 (150 bp cDNA), run the shared extraction (sc_extract.sh, CDS-only reference, UMI_LEN=12),
# then delete the FASTQs. Output data/hla_reads/TRI_sc<NN>.hla.fastq.gz.
set -euo pipefail
S=/data/lab/data/research/sc_benchmark
row=$(sed -n "${SLURM_ARRAY_TASK_ID}p" <<'EOF'
SRR37588347 39
SRR37588346 40
SRR37588345 41
SRR37588344 42
EOF
)
run=${row% *}; lib=${row#* }
O=$S/data/fastq/trinity; mkdir -p $O
for rd in R1 R2; do
  u=https://sra-pub-src-1.s3.amazonaws.com/$run/DCK-sc${lib}_$rd.fastq.gz.1
  want=$(curl -sI "$u" | awk 'tolower($1)=="content-length:"{print $2+0}')
  for a in $(seq 1 10); do
    curl -sS -C - --retry 10 --retry-delay 30 -o $O/sc${lib}_$rd.fastq.gz "$u" || true
    [ "$(stat -c %s $O/sc${lib}_$rd.fastq.gz)" = "$want" ] && break
    echo "attempt $a: $(stat -c %s $O/sc${lib}_$rd.fastq.gz) of $want bytes"; sleep 60
  done
  [ "$(stat -c %s $O/sc${lib}_$rd.fastq.gz)" = "$want" ] || { echo "DOWNLOAD_FAILED $rd"; exit 1; }
  echo "$rd ok $want bytes"
done
UMI_LEN=12 bash $S/scripts/sc_extract.sh TRI_sc$lib $O/sc${lib}_R1.fastq.gz $O/sc${lib}_R2.fastq.gz
[ -s $S/data/hla_reads/TRI_sc$lib.hla.fastq.gz ] && rm -f $O/sc${lib}_R1.fastq.gz $O/sc${lib}_R2.fastq.gz
echo TRINITY_DONE
