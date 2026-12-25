#!/usr/bin/env bash
# bash run.sh <r1.fq.gz> <r2.fq.gz|-> <workdir> <threads>
# HLApers documented genotyping command (STAR-Salmon pipeline, default parameters):
#   hlapers genotype -i <STAR index> -t transcripts_MHC_HLAsupp.fa -1 R1 -2 R2 -p N -o <prefix>
# Output: <workdir>/hlapers_genotypes.tsv (locus, allele)
set -uo pipefail
r1=$1 r2=$2 wd=$3 t=$4
cd "$wd" || exit 1
if [ "$r2" = "-" ] || [ -z "$r2" ]; then
  echo "HLApers 'genotype' (STAR-Salmon) is paired-end only: it always passes -1/-2 to salmon. Single-end input unsupported." >&2
  exit 2
fi
echo "STAR $(STAR --version) | $(salmon --version 2>&1) | $(R --version | head -1)"
"$HLAPERS" genotype -i "$HLAPERS_INDEX" -t "$HLAPERS_TX" -1 "$r1" -2 "$r2" -p "$t" -o "$wd/hlapers"
rc=$?
# the HLApers script itself has no error handling (always exits 0); flag a run that produced no genotype table
if [ "$rc" -eq 0 ] && [ ! -s "$wd/hlapers_genotypes.tsv" ]; then
  echo "hlapers_genotypes.tsv missing or empty" >&2; rc=1
fi
exit $rc
