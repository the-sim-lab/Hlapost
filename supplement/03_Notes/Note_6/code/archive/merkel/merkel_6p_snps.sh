#!/usr/bin/env bash
#SBATCH --job-name=mcc_6p
# Set the cluster-specific account locally.
# Set the cluster-specific qos locally.
#SBATCH --partition=hpg-default
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=/data/lab/data/research/sc_benchmark/logs/mcc_6p_%j.log
# Merkel 6p LOH test, step 2: cell-group BAMs (PBMC immune cells; tumour cells), UMI-deduplicated by
# (CB, UMI, position, strand); germline heterozygous SNPs on chr6 from PBMC; allele counts per SNP in both groups.
set -euo pipefail
module load bcftools/1.19
S=/data/lab/data/research/sc_benchmark; D=$S/results/MCC/chr6
ST=/data/lab/.conda/envs/bulk_benchmark/bin/samtools; PY=/data/lab/.conda/envs/bulk_benchmark/bin/python3
[ -s $D/chr6.fa ] || { awk '/^>/{p=($1==">6")} p' /data/reference/hisat2/grch38/genome.fa > $D/chr6.fa; $ST faidx $D/chr6.fa; }
awk -F'\t' 'NR>1 && $3=="PBMC_immune"{print $1}' $S/data/merkel/geo/cell_annotation.tsv > $D/cb_pbmc.txt
awk -F'\t' 'NR>1 && $3=="tumor_cell"{print $1}' $S/data/merkel/geo/cell_annotation.tsv > $D/cb_tumor.txt
mk() {  # group cbfile bam...
  local g=$1 cb=$2; shift 2
  $ST merge -f -o - "$@" 2>/dev/null | $ST view -h - 2>/dev/null | $PY -c '
import sys
cbs = set(open(sys.argv[1]).read().split()); seen = set(); last = None
for line in sys.stdin:
    if line[0] == "@":
        sys.stdout.write(line); continue
    f = line.split("\t", 6)
    _, cb, umi = f[0].rsplit("_", 2)
    if cb not in cbs: continue
    pos = (f[2], f[3])
    if pos != last: seen = set(); last = pos
    k = (cb, umi, int(f[1]) & 16)
    if k in seen: continue
    seen.add(k); sys.stdout.write(line)
' $cb | $ST sort -o $D/$g.bam - 2>/dev/null
  $ST index $D/$g.bam 2>/dev/null
}
mk pbmc $D/cb_pbmc.txt $D/SRR7692286.chr6.bam $D/SRR7692287.chr6.bam
mk tumor $D/cb_tumor.txt $D/SRR7692288.chr6.bam $D/SRR7692289.chr6.bam
echo "pbmc $($ST view -c $D/pbmc.bam 2>/dev/null) tumor $($ST view -c $D/tumor.bam 2>/dev/null)"
bcftools mpileup -f $D/chr6.fa -a AD,DP -q 50 -Q 20 -d 1000000 -Ou $D/pbmc.bam | bcftools call -mv -Oz -o $D/pbmc_calls.vcf.gz
bcftools view -i 'GT="het" && TYPE="snp" && FMT/DP>=20 && QUAL>=30' -Oz -o $D/pbmc_het.vcf.gz $D/pbmc_calls.vcf.gz; bcftools index $D/pbmc_het.vcf.gz
bcftools query -f '%CHROM\t%POS\n' $D/pbmc_het.vcf.gz > $D/het_sites.tsv
for g in pbmc tumor; do
  bcftools mpileup -f $D/chr6.fa -a AD -q 50 -Q 20 -d 1000000 -T $D/het_sites.tsv -Ou $D/$g.bam | bcftools query -f '%POS\t%REF\t%ALT\t[%AD]\n' > $D/${g}_ad.tsv
done
echo "het sites: $(wc -l < $D/het_sites.tsv)"
