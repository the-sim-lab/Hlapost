#!/usr/bin/env bash
#SBATCH --job-name=beta_sim
# Set the cluster-specific account locally.
# Set the cluster-specific qos locally.
#SBATCH --partition=hpg-default
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=24
#SBATCH --mem=96G
#SBATCH --output=/data/lab/data/research/bulk_graph_benchmark/logs/beta_sim_%j.log
# Make the known-beta mixtures, then run the separate beta path (scripts/hlapost_beta.py) on each with the
# true germline genotype given for the mixed locus (tumour-normal style), and once without (genotype
# called by hlapost itself). Output: results/beta_sim/runs/<mix>/<cond>/{given,called}.json
set -uo pipefail
ROOT=/data/lab/data/research/bulk_graph_benchmark
export PY=/data/lab/.conda/envs/bulk_benchmark/bin/python3 ROOT
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
O=$ROOT/results/beta_sim
[ -s $O/manifest.tsv ] || $PY $ROOT/scripts/beta_sim/make_mixtures.py || exit 1
run() {  # mix cond allele_a allele_b
  local d=$ROOT/results/beta_sim/runs/$1/$2 r=$ROOT/results/beta_sim/reads/$1/$2; mkdir -p $d
  $PY $ROOT/scripts/hlapost_beta.py --r1 ${r}_R1.fq.gz --r2 ${r}_R2.fq.gz --genotype "$3,$4" --out $d/given.json > $d/given.log 2>&1
  local e1=$?
  $PY $ROOT/scripts/hlapost_beta.py --r1 ${r}_R1.fq.gz --r2 ${r}_R2.fq.gz --out $d/called.json > $d/called.log 2>&1
  echo "$1 $2 given=$e1 called=$?"
}
export -f run
tail -n +2 $O/manifest.tsv | awk -F'\t' '{print $1, $13, $5, $6}' | xargs -P 24 -L 1 bash -c 'run "$0" "$1" "$2" "$3"' > $O/status.txt 2>&1
echo "done: $(grep -c 'given=0 called=0' $O/status.txt) / $(wc -l < $O/status.txt)"
