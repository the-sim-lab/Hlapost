#!/usr/bin/env bash
# bash run.sh <r1.fq.gz> <r2.fq.gz|-> <workdir> <threads>
# RNA2HLA types every FASTQ found in a folder (-f); paired-end mates are recognised by the _1/_2 suffix, any other
# FASTQ is treated as single-end. We therefore symlink the input(s) into <workdir>/in with those names and run the
# documented command with defaults (-c 0.05, -g 5, no trimming); only -p (bowtie threads) is set to <threads>.
set -uo pipefail
r1=$1 r2=$2 wd=$3 t=$4
: "${RNA2HLA_DIR:?source tool.env}"
cd "$wd" || exit 2
rm -rf in && mkdir in
if [ "$r2" = "-" ] || [ -z "$r2" ]; then
  ln -s "$(readlink -f "$r1")" in/sample.fastq.gz
else
  ln -s "$(readlink -f "$r1")" in/sample_1.fastq.gz
  ln -s "$(readlink -f "$r2")" in/sample_2.fastq.gz
fi
python "$RNA2HLA_DIR/RNA2HLA.py" -f in -p "$t"
