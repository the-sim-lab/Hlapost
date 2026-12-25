#!/usr/bin/env bash
# bash run.sh <r1.fq.gz> <r2.fq.gz|-> <workdir> <threads>
# HLAProfiler predict exactly as in the README example, with the defaults (-allele_refinement all, -minimum_reads 100,
# k-mer profile simulation defaults) and the authors' prebuilt database. HLAProfiler is paired-end only.
set -uo pipefail
r1=$1 r2=$2 wd=$3 t=$4
: "${HLAP_DB_DIR:?source tool.env}"
cd "$wd" || exit 2
if [ "$r2" = "-" ] || [ -z "$r2" ]; then
  echo "HLAProfiler supports paired-end RNA-seq only (predict requires -fastq1 and -fastq2); single-end input not run." >&2
  exit 3
fi
rm -rf in out && mkdir in out
# HLAProfiler names the sample by stripping _1.f(ast)q(.gz) from fastq1
ln -s "$(readlink -f "$r1")" in/sample_1.fastq.gz
ln -s "$(readlink -f "$r2")" in/sample_2.fastq.gz
DB=$HLAP_DB_DIR/$HLAP_DB_NAME
perl "$HLAP_PL" predict \
  -fastq1 in/sample_1.fastq.gz -fastq2 in/sample_2.fastq.gz \
  -database_name "$HLAP_DB_NAME" -database_dir "$HLAP_DB_DIR" \
  -reference "$DB/data/reference/hla.ref.merged.fa" \
  -threads "$t" -output_dir out -allele_refinement all \
  -kraken_path "$HLAP_KRAKEN" -l sample.HLAProfiler.log
rc=$?
cat sample.HLAProfiler.log 2>/dev/null | tail -50
[ -s out/sample/sample.HLATypes.txt ] || { echo "no HLATypes output" >&2; [ $rc = 0 ] && rc=1; }
exit $rc
