#!/usr/bin/env bash
# HLA-VBSeq, "v2 HLA database" workflow from http://nagasakilab.csml.org/hla/ (FASTQ input; reads are already
# restricted to the HLA region, which replaces the authors' BAM read-extraction step):
#   bwa mem -t T -P -L 10000 -a hla_all_v2.fasta R1 [R2] > part.sam
#   java -jar HLAVBSeq.jar hla_all_v2.fasta part.sam result.txt --alpha_zero 0.01 [--is_paired]
#   parse_result.pl Allelelist_v2.txt result.txt > prediction.txt            (per-allele depth table, informational)
#   call_hla_digits.py -v result.txt -a Allelelist_v2.txt -r <mean read length> -d 4 [--ispaired] > report.d4.txt
# Usage: run.sh <r1.fq.gz> <r2.fq.gz|-> <workdir> <threads>
set -euo pipefail
r1=$1 r2=$2 wd=$3 t=$4
cd "$wd"
: "${HLAVBSEQ_REF:?source tool.env}"
pe=0; [ "$r2" != "-" ] && [ -n "$r2" ] && pe=1
reads=("$r1"); [ $pe = 1 ] && reads+=("$r2")
# -r of call_hla_digits.py = "mean single read length"; measured on R1 (the authors' example uses 90 for their data)
rlen=$(gzip -dc "$r1" | awk 'NR%4==2{n++; s+=length($0)} END{if(n) printf "%.1f", s/n; else print 0}')
echo "paired=$pe mean_read_length=$rlen"
bwa mem -t "$t" -P -L 10000 -a "$HLAVBSEQ_FASTA" "${reads[@]}" > part.sam 2> bwa.log
if [ $pe = 1 ]; then
  java -jar "$HLAVBSEQ_JAR" "$HLAVBSEQ_FASTA" part.sam result.txt --alpha_zero 0.01 --is_paired
else
  java -jar "$HLAVBSEQ_JAR" "$HLAVBSEQ_FASTA" part.sam result.txt --alpha_zero 0.01
fi
perl "$HLAVBSEQ_REF/parse_result.pl" "$HLAVBSEQ_ALLELES" result.txt > prediction.txt
popt=(); [ $pe = 1 ] && popt=(--ispaired)
python "$HLAVBSEQ_REF/call_hla_digits.py" -v result.txt -a "$HLAVBSEQ_ALLELES" -r "$rlen" -d 4 "${popt[@]}" > report.d4.txt
cat report.d4.txt
