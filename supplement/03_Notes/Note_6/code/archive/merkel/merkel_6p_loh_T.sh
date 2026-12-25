#!/usr/bin/env bash
#SBATCH --job-name=mcc_6p_lohT
# Set the cluster-specific account locally.
# Set the cluster-specific qos locally.
#SBATCH --partition=hpg-default
#SBATCH --time=3:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=/data/lab/data/research/sc_benchmark/logs/mcc_6p_lohT_%j.log
# Same as step c) of merkel_6p_loh.sh, but streams the BAMs once with -T (sites as a target filter) instead of
# -R (one index jump per site: with deep, long-spliced HLA pileups -R re-reads the same reads at every site and
# ran >3 h). Reuses the filtered BAMs and het_sites.txt from results/MCC/chr6_lohtest; writes to chr6_lohtest_T.
set -euo pipefail
module load bcftools/1.23.1
S=/data/lab/data/research/sc_benchmark; I=$S/results/MCC/chr6_lohtest; O=$S/results/MCC/chr6_lohtest_T
mkdir -p $O; cd $O
bcftools mpileup -f $I/chr6.fa -a AD -q 60 -Q 20 -d 100000 -T $I/het_sites.txt -Ou $I/pbmc_cells.bam $I/tumour_cells.bam \
  | bcftools query -f '%POS\t%REF\t%ALT\t[%AD\t]\n' > ad_pbmc_tumour.tsv
echo "het sites: $(wc -l < $I/het_sites.txt), rows: $(wc -l < ad_pbmc_tumour.tsv)"
LOH_DIR=$O /data/lab/.conda/envs/bulk_benchmark/bin/python3 $S/scripts/merkel_6p_loh.py
