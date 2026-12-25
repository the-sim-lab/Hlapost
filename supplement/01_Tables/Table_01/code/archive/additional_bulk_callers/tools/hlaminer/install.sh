#!/usr/bin/env bash
# Idempotent installer for HLAminer v1.4 (HPRA = read-alignment mode, RNA-seq scripts).
# - conda env  : $HB_ENV_ROOT/hb_hlaminer (default /data/lab/.conda/envs/hb_hlaminer)
# - code       : tools/hlaminer/src  (git clone of https://github.com/bcgsc/HLAminer pinned to $COMMIT)
# - reference  : tools/hlaminer/ref  (the bundled database/HLA_ABC_CDS.fasta.gz + hla_nom_p.txt, bwa index -a is)
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
ENV_ROOT=${HB_ENV_ROOT:-/data/lab/.conda/envs}
ENV=$ENV_ROOT/hb_hlaminer
COMMIT=64b80df767bcb1628dffce20dbdb0e7cf9406669   # master, 2026-09-03 (HLAminer v1.4)

command -v conda >/dev/null 2>&1 || module load conda
if [ ! -x "$ENV/bin/bwa" ]; then
  # bwa 0.7.17-r1188 is the version named in bin/HPRArnaseq_classI.sh ("Running bwa v0.7.17-r1188")
  if [ -f "$HERE/env.yml" ]; then
    conda env create -p "$ENV" -f "$HERE/env.yml"
  else
    conda create -y -p "$ENV" -c conda-forge -c bioconda --override-channels \
      bwa=0.7.17 perl=5.32 python=3.11 samtools=1.21
  fi
fi

if [ ! -d "$HERE/src/.git" ]; then
  git clone https://github.com/bcgsc/HLAminer "$HERE/src"
fi
git -C "$HERE/src" checkout -q "$COMMIT"
chmod +x "$HERE/src/HLAminer-1.4/bin/HLAminer.pl"

# Bundled HLA-I CDS database (IPD-IMGT/HLA 3.60.0, Apr 2025, as shipped in the repo) + P-designation file.
mkdir -p "$HERE/ref"
DB=$HERE/src/HLAminer-1.4/database
if [ ! -s "$HERE/ref/HLA_ABC_CDS.fasta.sa" ]; then
  gzip -dc "$DB/HLA_ABC_CDS.fasta.gz" > "$HERE/ref/HLA_ABC_CDS.fasta"
  cp "$DB/hla_nom_p.txt" "$HERE/ref/hla_nom_p.txt"
  # same command as database/updateHLAcoding.sh
  (cd "$HERE/ref" && "$ENV/bin/bwa" index -a is HLA_ABC_CDS.fasta)
fi
echo "hlaminer installed: env=$ENV code=$HERE/src@$COMMIT ref=$HERE/ref"
