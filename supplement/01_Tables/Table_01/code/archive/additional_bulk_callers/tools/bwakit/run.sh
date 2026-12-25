#!/usr/bin/env bash
# bwa.kit 0.7.15, documented usage (bwa.kit/README.md):  run-bwamem -o out -H hs38DH.fa read1.fq read2.fq | sh
# (-H = HLA typing: bwa-postalt.js writes reads hitting the HLA-* contigs of hs38DH per gene, run-HLA/typeHLA.sh
#  assembles them with fermi2, maps IMGT CDS onto the contigs and types; output out.hla.top / out.hla.all).
# Only -t (threads) is added. Single-end: run-bwamem is given one file (it then cats it into bwa mem -p,
# whose smart pairing treats unpaired names as single-end reads).
# Usage: run.sh <r1.fq.gz> <r2.fq.gz|-> <workdir> <threads>
set -uo pipefail
r1=$1 r2=$2 wd=$3 t=$4
cd "$wd" || exit 1
: "${BWAKIT:?source tool.env}"
# fermi2 aborts (assertion in fm6_unitig) on near-empty class-II read sets; do not leave 67 MB core files per crash
ulimit -c 0
reads=("$r1"); [ "$r2" != "-" ] && [ -n "$r2" ] && reads+=("$r2")
"$BWAKIT/run-bwamem" -o out -t "$t" -H "$BWAKIT_IDX" "${reads[@]}" > cmd.sh || exit $?
cat cmd.sh
sh cmd.sh
rc=$?
# the generated script ends with 'rm', so its exit code says nothing about bwa; check the mapping finished
grep -q '\[main\] Real time' out.log.bwamem || { echo "bwa mem did not finish"; tail -5 out.log.bwamem; exit 1; }
[ -f out.hla.top ] || { echo "no out.hla.top"; exit 1; }
cat out.hla.top
# out.hla.all (all genotypes consistent with the contigs; informational) reaches 0.5 GB when typing fails: compress it
[ -f out.hla.all ] && gzip -f out.hla.all
exit $rc
