#!/usr/bin/env bash
# HLAforest (Kim & Pourmand 2013) - the documented RNA-seq pipeline scripts/CallHaplotypesPE.sh, run step by step with
# the variables of scripts/config.sh set for this install (README 1.1: users must edit HLAFOREST_HOME / CONFIG_PATH):
#   bowtie -p T --al tmp_hla_hits <idx> -1 r1 -2 r2            (recruit read pairs aligning to the HLA reference)
#   bowtie -p T --sam --all <idx> -1 tmp_hla_hits_1 -2 tmp_hla_hits_2 > hla_aligned_pairs.sam
#   build-forest.pl -reads hla_aligned_pairs.sam -o hla_aligned_pairs -b 50000
#   prune2.pl -threshold 0.05 -t 2..5 (iterative tier pruning) ; call-haplotypes.pl -threshold .3 > haplotypes.txt
# (call-haplotypes.pl carries a 1-line crash fix, patches/call-haplotypes_undef_minor.patch, applied by install.sh)
# Paired-end only: the authors document/ship only a paired-end pipeline (CallHaplotypesPE*.sh); single-end input exits 3.
# Usage: bash run.sh <r1.fq.gz> <r2.fq.gz|-> <workdir> <threads>
set -euo pipefail
r1=$1 r2=$2 wd=$3 t=${4:-1}
: "${HLAFOREST_HOME:?}"
if [ "$r2" = "-" ] || [ -z "$r2" ]; then
  echo "HLAforest supports paired-end reads only (CallHaplotypesPE.sh); no single-end pipeline is provided" >&2
  exit 3
fi
# --- scripts/config.sh (values unchanged except paths / thread count) ---
SCRIPT_PATH=$HLAFOREST_HOME/scripts
BOWTIE_INDEXES=$HLAFOREST_REF/       # bundled reference/ (bowtie index hla_nuc_nospace_filtered.*)
BOWTIE_INDEX=hla_nuc_nospace_filtered
NUM_THREADS=$t
TREES_IN_FOREST=50000
PERL5LIB=${PERL5LIB:+$PERL5LIB:}$SCRIPT_PATH
export PERL5LIB BOWTIE_INDEXES BOWTIE_INDEX NUM_THREADS SCRIPT_PATH TREES_IN_FOREST
# --- scripts/CallHaplotypesPE.sh ---
OUT_DIR=$wd
TMP_DIR=$OUT_DIR/tmp
mkdir -p "$TMP_DIR"
# build-forest-from-fastq.sh (MAX_TREES_FLAG is not exported by config.sh, so no -n limit is applied there either)
FILTERED_PREFIX=$TMP_DIR/tmp_hla_hits
ALIGNED_PAIRS=$TMP_DIR/hla_aligned_pairs.sam
FOREST_PAIRS=$TMP_DIR/hla_aligned_pairs
bowtie -p "$NUM_THREADS" --al "$FILTERED_PREFIX" "$BOWTIE_INDEX" -1 "$r1" -2 "$r2" > /dev/null
bowtie -p "$NUM_THREADS" --sam --all "$BOWTIE_INDEX" -1 "${FILTERED_PREFIX}_1" -2 "${FILTERED_PREFIX}_2" > "$ALIGNED_PAIRS"
perl "$SCRIPT_PATH/build-forest.pl" -reads "$ALIGNED_PAIRS" -o "$FOREST_PAIRS" -b "$TREES_IN_FOREST"
rm -f "$ALIGNED_PAIRS" "${FILTERED_PREFIX}_1" "${FILTERED_PREFIX}_2"
# prune2.pl always ends with exit(1) (see source), so its exit status is not an error signal.
perl "$SCRIPT_PATH/prune2.pl" -threshold 0.05 -f "$(echo "$TMP_DIR"/*.forest | tr " " ",")" -t 2 > "$TMP_DIR/t2.txt" || true
perl "$SCRIPT_PATH/prune2.pl" -threshold 0.05 -f "$(echo "$TMP_DIR"/*.forestpruned | tr " " ",")" -t 3 > "$TMP_DIR/t3.txt" || true
perl "$SCRIPT_PATH/prune2.pl" -threshold 0.05 -f "$(echo "$TMP_DIR"/*.forestprunedpruned | tr " " ",")" -t 4 > "$TMP_DIR/t4.txt" || true
perl "$SCRIPT_PATH/prune2.pl" -threshold 0.05 -f "$(echo "$TMP_DIR"/*.forestprunedprunedpruned | tr " " ",")" -t 5 > "$TMP_DIR/t5.txt" || true
# CallHaplotypesPE.sh passes "-threshold .3"; current Getopt::Long rejects ".3" (and silently keeps the 0.15 default), so
# the same value is written as 0.3. call-haplotypes.pl also always ends with exit(1).
perl "$SCRIPT_PATH/call-haplotypes.pl" -threshold 0.3 -2 "$TMP_DIR/t2.txt" -3 "$TMP_DIR/t3.txt" -4 "$TMP_DIR/t4.txt" -5 "$TMP_DIR/t5.txt" > "$OUT_DIR/haplotypes.txt" || true
# forests are large Perl Storable dumps; drop them once haplotypes are called
rm -f "$TMP_DIR"/*.forest*
test -s "$OUT_DIR/haplotypes.txt"
