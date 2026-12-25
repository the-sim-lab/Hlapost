#!/usr/bin/env bash
# HLAminer v1.4 HPRA (read alignment) for RNA-seq, class I, exactly as in the authors' scripts
#   paired-end : bin/HPRArnaseq_classI.sh     (bwa aln -e 0 -o 0 ; bwa sampe -o 1000 ; HLAminer.pl -a aln.sam -h HLA_ABC_CDS.fasta -s 500)
#   single-end : bin/HPRArnaseq_classI_SE.sh  (bwa aln -e 0 -o 0 ; bwa samse          ; HLAminer.pl -a aln.sam -e 1 -h HLA_ABC_CDS.fasta -s 500)
# Only deviations: absolute paths, bwa aln -t <threads>, and -p pointing at the bundled hla_nom_p.txt (which is the
# script's built-in default location ../database/hla_nom_p.txt in the authors' directory layout).
# Usage: bash run.sh <r1.fq.gz> <r2.fq.gz|-> <workdir> <threads>
set -euo pipefail
r1=$1 r2=$2 wd=$3 t=${4:-1}
: "${HLAMINER_BIN:?}" "${HLAMINER_DB:?}" "${HLAMINER_P:?}"
cd "$wd"
echo "Running bwa $(bwa 2>&1 | grep Version)"
if [ "$r2" = "-" ] || [ -z "$r2" ]; then
  bwa aln -t "$t" -e 0 -o 0 "$HLAMINER_DB" "$r1" > aln_test.1.sai
  bwa samse "$HLAMINER_DB" aln_test.1.sai "$r1" > aln.sam
  echo "Predicting HLA..."
  perl "$HLAMINER_BIN/HLAminer.pl" -a aln.sam -e 1 -h "$HLAMINER_DB" -p "$HLAMINER_P" -s 500
else
  bwa aln -t "$t" -e 0 -o 0 "$HLAMINER_DB" "$r1" > aln_test.1.sai
  bwa aln -t "$t" -e 0 -o 0 "$HLAMINER_DB" "$r2" > aln_test.2.sai
  bwa sampe -o 1000 "$HLAMINER_DB" aln_test.1.sai aln_test.2.sai "$r1" "$r2" > aln.sam
  echo "Predicting HLA..."
  perl "$HLAMINER_BIN/HLAminer.pl" -a aln.sam -h "$HLAMINER_DB" -p "$HLAMINER_P" -s 500
fi
rm -f aln_test.1.sai aln_test.2.sai
test -s HLAminer_HPRA.csv
