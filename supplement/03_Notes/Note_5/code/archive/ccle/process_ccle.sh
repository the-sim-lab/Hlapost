#!/usr/bin/env bash
#SBATCH --job-name=ccle_proc
# Set the cluster-specific account locally.
# Set the cluster-specific qos locally.
#SBATCH --partition=hpg-default
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=/data/lab/data/research/ccle/logs/proc_%A_%a.log
# Per CCLE run (array index -> line of truth/runs.txt): shared HLA read extraction (bulk extract_hla_reads.sh),
# then hlapost genotype + separate beta path (v8 config: G-group decision + learned error/noise),
# then delete the raw FASTQ once the extracted reads exist (recorded in research/DATA_MANIFEST.csv).
set -uo pipefail
R=/data/lab/data/research/ccle; B=/data/lab/data/research/bulk_graph_benchmark
PY=/data/lab/.conda/envs/bulk_benchmark/bin/python3
r=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" $R/truth/runs.txt); s=CCLE_$r
f1=$R/data/fastq/${r}_1.fastq.gz; f2=$R/data/fastq/${r}_2.fastq.gz
for i in $(seq 1 240); do [ -s $f2 ] && [ -s $f1 ] && break; sleep 60; done
H=$B/data/hla_reads/${s}_R1.hla.fastq.gz
if [ ! -s $H ]; then
  $B/scripts/extract_hla_reads.sh $s $f1 $f2 > $R/logs/extract_$r.log 2>&1 || { echo "EXTRACT_FAILED $r"; exit 1; }
  rm -f $B/data/hla_reads/$s.sam
fi
mkdir -p $R/results/beta
export OMP_NUM_THREADS=1 HLAPOST_GLEVEL=1 HLAPOST_LEARN=1
/usr/bin/time -f "%e %M" -o $R/results/beta/$r.time $PY $B/scripts/hlapost_beta.py --r1 $H --r2 ${H/_R1./_R2.} --out $R/results/beta/$r.json > $R/results/beta/$r.log 2>&1
rc=$?
[ -s $H ] && [ -s ${H/_R1./_R2.} ] && rm -f $f1 $f2 && echo "raw deleted $r"
echo "$r beta exit=$rc"
