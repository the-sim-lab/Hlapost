#!/usr/bin/env bash
# bash run.sh <r1> <r2|-> <workdir> <threads>
# T1K documented RNA-seq HLA mode: run-t1k --preset hla -f hlaidx_rna_seq.fa, all other parameters default.
# Main output: <workdir>/t1k_genotype.tsv
set -uo pipefail
r1=$1 r2=$2 wd=$3 t=$4
: "${T1K_BIN:?source tool.env}" "${T1K_REF:?source tool.env}"
cd "$wd" || exit 1
if [ "$r2" = "-" ] || [ -z "$r2" ]; then in=(-u "$r1"); else in=(-1 "$r1" -2 "$r2"); fi
perl "$T1K_BIN/run-t1k" "${in[@]}" --preset hla -f "$T1K_REF" -t "$t" -o t1k --od "$wd"
