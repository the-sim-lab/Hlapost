#!/usr/bin/env bash
# Build the input layout that bin/make_tasks.py expects (HB_BULK_ROOT), from the folders already downloaded from
# HiPerGator, using symlinks (no copying):
#   $OUT/data/hla_reads/                     full-depth HLA reads, GEUVADIS (+ CCLE, E-MTAB-197) and MAGE
#   $OUT/results/frozen_large/reads/<tag>/   GEUVADIS downsampled reads
#   $OUT/results/mage_test/reads/<tag>/      MAGE downsampled reads
#   $OUT/truth/{large_holdout_samples,mage_sbt_samples}.tsv
# Usage: bin/setup_inputs.sh <HLA_transfer_20261023 dir> <HLA_MAGE dir> <OUT dir>
# Then:  export HB_BULK_ROOT=<OUT dir>; python3 bin/make_tasks.py geuvadis267 > tasks/geuvadis267_priority.tsv  (and mage196)
set -euo pipefail
TR=$(cd "$1" && pwd); MG=$(cd "$2" && pwd); mkdir -p "$3"; OUT=$(cd "$3" && pwd)
KIT=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$OUT/data/hla_reads" "$OUT/results/frozen_large" "$OUT/results/mage_test" "$OUT/truth"
ln -sf "$TR"/2_processed_intermediate/bulk_graph_benchmark/hla_reads/*.hla.fastq.gz "$OUT/data/hla_reads/"
ln -sf "$MG"/hla_reads/*.hla.fastq.gz "$OUT/data/hla_reads/"
ln -sfn "$TR/1_code_results_docs/bulk_graph_benchmark/results/frozen_large/reads" "$OUT/results/frozen_large/reads"
ln -sfn "$MG/downsampled_reads" "$OUT/results/mage_test/reads"
cp "$KIT/truth/geuvadis267_truth.tsv" "$OUT/truth/large_holdout_samples.tsv"
cp "$KIT/truth/mage196_truth.tsv" "$OUT/truth/mage_sbt_samples.tsv"
echo "full-depth files: $(ls "$OUT/data/hla_reads" | wc -l)  (expect >= 1316: 267x2 GEUVADIS + 196x2 MAGE + others)"
echo "GEUVADIS downsampled individuals: $(ls "$OUT/results/frozen_large/reads/" | wc -l)  (expect 267)"
echo "MAGE downsampled individuals:     $(ls "$OUT/results/mage_test/reads/" | wc -l)  (expect 196)"
echo "now: export HB_BULK_ROOT=$OUT"
