#!/usr/bin/env bash
#SBATCH --job-name=ccle_ena
# Set the cluster-specific account locally.
# Set the cluster-specific qos locally.
#SBATCH --partition=hpg-default
#SBATCH --time=2-00:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --output=/data/lab/data/research/ccle/logs/ena_fetch_%j.log
# ENA download (md5-checked) of CCLE runs listed in truth/missing.txt (SRA fasterq-dump segfaulted on these)
set -uo pipefail
R=/data/lab/data/research/ccle; O=$R/data/fastq
for r in $(cat $R/truth/missing.txt); do
  curl -s "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$r&result=read_run&fields=fastq_ftp,fastq_md5&format=tsv" | tail -1 > $O/$r.meta
  IFS=$'\t' read -r acc ftp md5 < $O/$r.meta; IFS=';' read -ra U <<< "$ftp"; IFS=';' read -ra M <<< "$md5"
  for i in 0 1; do
    f=$O/$(basename ${U[$i]})
    for a in 1 2 3; do [ -s $f ] && [ "$(md5sum $f | cut -d' ' -f1)" = "${M[$i]}" ] && break; wget -q -O $f "https://${U[$i]}"; done &
  done; wait; rm -f $O/$r.meta; echo "$r done"
done
echo FETCH_DONE
