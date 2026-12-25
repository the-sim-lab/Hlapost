#!/usr/bin/env bash
#SBATCH --job-name=arcas_quant
# Set the cluster-specific account locally.
# Set the cluster-specific qos locally.
#SBATCH --partition=hpg-default
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=24
#SBATCH --mem=64G
#SBATCH --output=/data/lab/data/research/bulk_graph_benchmark/logs/arcas_quant_%j.log
# Baseline beta estimator on the known-beta mixtures: arcasHLA customize (true genotype of the mixed locus,
# --transcriptome none) once per mixture, then arcasHLA quant on every condition (same reads as hlapost-beta).
set -uo pipefail
B=/data/lab/data/research/bulk_graph_benchmark; A=/data/lab/data/research/repos/arcashla
export PATH=/data/lab/.conda/envs/baseline_arcashla/bin:$PATH B A
O=$B/results/beta_sim/arcas; mkdir -p $O/ref
tail -n +2 $B/results/beta_sim/manifest.tsv | cut -f1,2,5,6 | sort -u | while IFS=$'\t' read -r mix l a b; do
  [ -s $O/ref/$mix.p ] || (cd $A && ./arcasHLA customize -G "$a,$b" -s $mix -g $l --transcriptome none -o $O/ref -t 2 > $O/ref/$mix.log 2>&1) &
  while [ $(jobs -rp | wc -l) -ge 12 ]; do sleep 1; done
done; wait
q() { local mix=$1 c=$2 d=$O/$1/$2; mkdir -p $d; r=$B/results/beta_sim/reads/$1/$2
  (cd $A && ./arcasHLA quant --ref $O/ref/$mix -o $d -t 1 --sample q ${r}_R1.fq.gz ${r}_R2.fq.gz > $d/log 2>&1); echo "$mix $c exit=$?"; }
export -f q; export O
tail -n +2 $B/results/beta_sim/manifest.tsv | awk -F'\t' '{print $1, $13}' | xargs -P 24 -L 1 bash -c 'q "$0" "$1"' > $O/status.txt
echo "done $(grep -c exit=0 $O/status.txt)/$(wc -l < $O/status.txt)"
