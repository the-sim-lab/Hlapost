#!/usr/bin/env bash
#SBATCH --job-name=mcc_6p_loh
# Set the cluster-specific account locally.
# Set the cluster-specific qos locally.
#SBATCH --partition=hpg-default
#SBATCH --time=6:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=/data/lab/data/research/sc_benchmark/logs/mcc_6p_loh_%j.log
# Merkel 6p LOH test, step 2 (input: chromosome-6 BAMs from merkel_chr6_align.sh, read name = <n>_<CB>_<UMI>):
#  a) cell-filtered, UMI-deduplicated BAMs: PBMC immune cells (runs 86+87), tumour cells (runs 88+89)
#  b) germline heterozygous SNVs called in PBMC (bcftools; DP>=20, ALT fraction 0.2-0.8, QUAL>=30)
#  c) allele counts at those SNVs in tumour cells -> merkel_6p_loh.py (region/gene classes, figure)
set -euo pipefail
module load bcftools/1.23.1
ST=/data/lab/.conda/envs/bulk_benchmark/bin/samtools
S=/data/lab/data/research/sc_benchmark; I=$S/results/MCC/chr6; O=$S/results/MCC/chr6_lohtest; mkdir -p $O; cd $O
awk -F'\t' 'NR>1 && $3=="PBMC_immune"{print $1}' $S/data/merkel/geo/cell_annotation.tsv > pbmc_cells.txt
awk -F'\t' 'NR>1 && $3=="tumor_cell"{print $1}' $S/data/merkel/geo/cell_annotation.tsv > tumour_cells.txt
[ -s chr6.fa ] || { cp $I/chr6.fa chr6.fa; $ST faidx chr6.fa; }
filt() {  # cells.txt out.bam bam1 bam2 : keep reads of listed cells, one read per (CB, UMI, start)
  $ST merge -o - $3 $4 | $ST view -h - | awk -v L=$1 'BEGIN{FS=OFS="\t"; while((getline c < L)>0) keep[c]=1}
     /^@/{print; next} {n=split($1,a,"_"); cb=a[2]; k=cb"_"a[3]"_"$4; if((cb in keep) && !(k in seen)){seen[k]=1; print}}' \
  | $ST sort -@4 -o $2 - && $ST index $2; }
filt pbmc_cells.txt pbmc_cells.bam $I/SRR7692286.chr6.bam $I/SRR7692287.chr6.bam
filt tumour_cells.txt tumour_cells.bam $I/SRR7692288.chr6.bam $I/SRR7692289.chr6.bam
bcftools mpileup -f chr6.fa -a AD,DP -q 60 -Q 20 -d 100000 -Ou pbmc_cells.bam | bcftools call -mv -Ou \
  | bcftools view -v snps -m2 -M2 -i 'QUAL>=30 && FMT/DP>=20' -Oz -o pbmc_snv.vcf.gz && bcftools index pbmc_snv.vcf.gz
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%AD]\n' pbmc_snv.vcf.gz | awk -F'\t' '{split($5,a,","); n=a[1]+a[2]; if(n>=20 && a[2]/n>=0.2 && a[2]/n<=0.8) print $1"\t"$2}' > het_sites.txt
bcftools mpileup -f chr6.fa -a AD -q 60 -Q 20 -d 100000 -R het_sites.txt -Ou pbmc_cells.bam tumour_cells.bam \
  | bcftools query -f '%POS\t%REF\t%ALT\t[%AD\t]\n' > ad_pbmc_tumour.tsv
echo "het sites: $(wc -l < het_sites.txt)"
/data/lab/.conda/envs/bulk_benchmark/bin/python3 $S/scripts/merkel_6p_loh.py
