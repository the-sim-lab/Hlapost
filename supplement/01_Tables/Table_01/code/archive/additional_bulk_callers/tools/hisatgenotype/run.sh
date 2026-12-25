#!/usr/bin/env bash
# bash run.sh <r1> <r2|-> <workdir> <threads>
# HISAT-genotype 1.3.x documented HLA typing command (devel/pre-int_test.sh / website):
#   hisatgenotype --base hla --locus-list A,B,C -1 R1 -2 R2      (paired)
#   hisatgenotype --base hla --locus-list A,B,C -U R              (single-end)
# Default parameters: reads are first re-extracted with the genotype_genome graph index (default behaviour), then
# typed on the hla graph; no --assembly. -p = threads for extraction, --pp = threads of the typing alignment
# (both only set CPU use; they do not change the algorithm). Report -> hisatgenotype_out/assembly_graph-hla.*.report
set -euo pipefail
r1=$1 r2=${2:--} wd=$3 t=${4:-2}
: "${HG_DIR:?source tools/hisatgenotype/tool.env}" "${HG_IDX:?}" "${HG_LOCI:?}"
cd "$wd"
export PATH="$HG_DIR:$HG_DIR/hisat2:$PATH"
export PYTHONPATH="$HG_DIR/hisatgenotype_modules${PYTHONPATH:+:$PYTHONPATH}"
# hisatgenotype prefixes -1/-2/-U with --in-dir (default "."), which turns absolute paths into "./<abs path>";
# link the inputs into the workdir and pass relative names so the default --in-dir works.
if [ "$r2" = "-" ] || [ -z "$r2" ]; then
  ln -sfn "$r1" reads.fq.gz
  inputs=(-U reads.fq.gz)
else
  ln -sfn "$r1" reads.1.fq.gz
  ln -sfn "$r2" reads.2.fq.gz
  inputs=(-1 reads.1.fq.gz -2 reads.2.fq.gz)
fi
rc=0
hisatgenotype --base hla --locus-list "$HG_LOCI" -z "$HG_IDX" -p "$t" --pp "$t" "${inputs[@]}" || rc=$?
# hisatgenotype catches per-sample exceptions into <date>_hisat-genotype.log (cwd) and still exits 0
for f in ./*_hisat-genotype.log; do [ -s "$f" ] && { echo "== $f"; cat "$f"; } >&2; done
if [ "$rc" -eq 0 ] && ! ls hisatgenotype_out/*.report >/dev/null 2>&1; then
  echo "ERROR: hisatgenotype produced no .report" >&2; rc=1
fi
exit "$rc"
