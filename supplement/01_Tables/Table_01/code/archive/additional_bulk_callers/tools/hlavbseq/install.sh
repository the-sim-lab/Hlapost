#!/usr/bin/env bash
# Idempotent installer for HLA-VBSeq (Nariai et al. 2015; v2 database, Mimori et al. 2018).
# Creates the conda env, downloads the jar / scripts / v2 HLA database from the authors' site
# (http://nagasakilab.csml.org/hla/) into tools/hlavbseq/ref and builds the bwa index of hla_all_v2.fasta.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
REF=$HERE/ref
if [ -d /data/lab/.conda/envs ]; then ENV=/data/lab/.conda/envs/hb_hlavbseq
else ENV=${HB_ENV_ROOT:?set HB_ENV_ROOT}/hb_hlavbseq; fi
command -v conda >/dev/null 2>&1 || module load conda
# 1) conda env: bwa (aligner used in the authors' workflow), Java 8 (jar is built against picard/sam 1.74),
#    python3 + pandas for call_hla_digits.py, perl for parse_result.pl, samtools/seqtk for convenience.
if [ ! -x "$ENV/bin/java" ] || [ ! -x "$ENV/bin/bwa" ] || ! "$ENV/bin/python" -c 'import pandas' 2>/dev/null; then
  conda create -y -p "$ENV" -c conda-forge -c bioconda --override-channels \
    bwa=0.7.17 samtools=1.17 openjdk=8 python=3.10 'pandas=1.5' perl
fi
# 2) authors' files (jar r1 builds, scripts, HLA v2 database = IMGT/HLA 3.31.0 + Japanese panel)
mkdir -p "$REF"; cd "$REF"
URL=http://nagasakilab.csml.org/hla
for f in HLAVBSeq.r1.jar bamNameIndex.r1.jar parse_result.pl call_hla_digits.py hla_all_v2.fasta Allelelist_v2.txt; do
  [ -s "$f" ] || { curl -fsSL --retry 3 -o "$f.tmp" "$URL/$f" && mv "$f.tmp" "$f"; }
done
chmod +x parse_result.pl call_hla_digits.py
md5sum HLAVBSeq.r1.jar hla_all_v2.fasta Allelelist_v2.txt call_hla_digits.py > MD5SUMS.txt
# 3) bwa index of the HLA allele database (small: ~17 MB fasta, < 1 min)
[ -s hla_all_v2.fasta.bwt ] || "$ENV/bin/bwa" index hla_all_v2.fasta
# 4) export env
conda env export -p "$ENV" --no-builds > "$HERE/env.yml"
echo "hlavbseq install OK: ENV=$ENV REF=$REF"
