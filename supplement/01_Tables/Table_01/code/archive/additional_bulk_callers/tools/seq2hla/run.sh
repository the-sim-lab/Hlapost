#!/usr/bin/env bash
# bash run.sh <r1> <r2|-> <workdir> <threads>
# seq2HLA 2.3 with default parameters (bowtie -a -v round(readlen/50); no trimming). Paired-end only.
set -euo pipefail
r1=$1 r2=${2:--} wd=$3 t=${4:-2}
if [ "$r2" = "-" ] || [ -z "$r2" ]; then
  echo "ERROR: seq2HLA supports paired-end input only (-1 and -2 are both required); got single-end input $r1" >&2
  exit 2
fi
: "${S2H_ENV:?S2H_ENV not set (source tools/seq2hla/tool.env)}"
cd "$wd"
export PATH="$S2H_ENV/bin:$PATH"     # python2.7, bowtie, R of the tool env must come first
# -r: output prefix; the directory must already exist (it is the workdir)
exec seq2HLA -1 "$r1" -2 "$r2" -r "$wd/sample" -p "$t"
