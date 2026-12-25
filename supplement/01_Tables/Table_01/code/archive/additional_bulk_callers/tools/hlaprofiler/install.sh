#!/usr/bin/env bash
# Idempotent installer for HLAProfiler (Buchkovich et al., Genome Med 2017; https://github.com/ExpressionAnalysis/HLAProfiler,
# non-commercial EA licence).
#  - env hb_hlaprofiler from bioconda: hlaprofiler 1.0.5 (= GitHub master 79539a4 / tag v1.0.5-nodb) + kraken-ea 0.10.5ea.3
#    (the authors' Kraken-0.10.5 fork that reads gzipped paired FASTQ and splits reads by taxonomic division).
#  - the authors' prebuilt database (GitHub release v1.0.0-db_only: tag tree hla_database/ + release assets database.kdb,
#    database.idx) into tools/hlaprofiler/ref/hla_database. This is the database the README tells users to download;
#    we do NOT run `HLAProfiler.pl build` (see NOTES.md).
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
ENV_ROOT=${HB_ENV_ROOT:-/data/lab/.conda/envs}
ENV=$ENV_ROOT/hb_hlaprofiler
REL=https://github.com/ExpressionAnalysis/HLAProfiler

if [ ! -x "$ENV/bin/HLAProfiler.pl" ] || [ ! -x "$ENV/bin/python" ]; then
  conda create -y -p "$ENV" --override-channels -c conda-forge -c bioconda \
    hlaprofiler=1.0.5 kraken-ea=0.10.5ea.3 python=3.11
fi

DB=$HERE/ref/hla_database
DL=$HERE/ref/download
mkdir -p "$DL"
if [ ! -s "$DB/database.kdb" ] || [ ! -s "$DB/database.idx" ] || [ ! -s "$DB/data/reference/hla.ref.merged.fa" ]; then
  [ -s "$DL/db_only.tar.gz" ] || curl -sSL -o "$DL/db_only.tar.gz" "$REL/archive/refs/tags/v1.0.0-db_only.tar.gz"
  [ -s "$DL/database.idx" ]   || curl -sSL -o "$DL/database.idx"   "$REL/releases/download/v1.0.0-db_only/database.idx"
  [ -s "$DL/database.kdb" ]   || curl -sSL -o "$DL/database.kdb"   "$REL/releases/download/v1.0.0-db_only/database.kdb"
  # sizes published on the GitHub release
  [ "$(stat -c %s "$DL/database.idx")" = 536870928 ]  || { echo "database.idx size mismatch"; exit 1; }
  [ "$(stat -c %s "$DL/database.kdb")" = 1479693628 ] || { echo "database.kdb size mismatch"; exit 1; }
  rm -rf "$DB" "$HERE/ref/HLAProfiler-1.0.0-db_only"
  tar -xzf "$DL/db_only.tar.gz" -C "$HERE/ref"
  mv "$HERE/ref/HLAProfiler-1.0.0-db_only/hla_database" "$DB"
  cp "$HERE/ref/HLAProfiler-1.0.0-db_only/LICENSE.md" "$HERE/ref/LICENSE.md"
  rm -rf "$HERE/ref/HLAProfiler-1.0.0-db_only"
  mv "$DL/database.idx" "$DL/database.kdb" "$DB/"
  rm -rf "$DL"
fi

# sanity
ls "$ENV"/share/hlaprofiler*/bin/HLAProfiler.pl >/dev/null 2>&1 || ls "$ENV/bin/HLAProfiler.pl" >/dev/null
CLASSIFY=$(ls "$ENV"/share/kraken-ea*/classify 2>/dev/null | head -1 || true)
[ -x "$CLASSIFY" ] || { echo "kraken-ea classify binary not found"; exit 1; }
echo "classify: $CLASSIFY"
[ -f "$HERE/env.yml" ] || conda env export -p "$ENV" --no-builds > "$HERE/env.yml"
echo "hlaprofiler install OK"
