#!/usr/bin/env bash
# Idempotent installer for HLAforest (Kim & Pourmand 2013).
# - conda env : $HB_ENV_ROOT/hb_hlaforest (default /data/lab/.conda/envs/hb_hlaforest): perl + BioPerl + List::MoreUtils + bowtie 1
# - code      : tools/hlaforest/src = author's git repo (https://github.com/hyjkim/hlaforest, "Automatically exported from
#               code.google.com/p/hlaforest"), pinned to the last commit $COMMIT, identical to the Google Code archive
#               https://storage.googleapis.com/google-code-archive-source/v2/code.google.com/hlaforest/source-archive.zip
# - reference : tools/hlaforest/ref = the bundled reference/ directory (IMGT hla_nuc.fasta + prebuilt bowtie index)
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
ENV_ROOT=${HB_ENV_ROOT:-/data/lab/.conda/envs}
ENV=$ENV_ROOT/hb_hlaforest
COMMIT=75edb464d27d265f45f380b401111e2f32c60d56   # 2015-03-08, last commit

command -v conda >/dev/null 2>&1 || module load conda
if [ ! -x "$ENV/bin/bowtie" ]; then
  if [ -f "$HERE/env.yml" ]; then
    conda env create -p "$ENV" -f "$HERE/env.yml"
  else
    conda create -y -p "$ENV" -c conda-forge -c bioconda --override-channels \
      bowtie=1.3.1 perl-bioperl=1.6.924 perl-list-moreutils python=3.11   # resolves to perl 5.22
  fi
fi

if [ ! -d "$HERE/src/.git" ]; then
  if ! git clone https://github.com/hyjkim/hlaforest "$HERE/src"; then
    tmp=$(mktemp -d)
    curl -fsSL -o "$tmp/src.zip" https://storage.googleapis.com/google-code-archive-source/v2/code.google.com/hlaforest/source-archive.zip
    (cd "$tmp" && unzip -q src.zip) && mv "$tmp/hlaforest" "$HERE/src" && rm -rf "$tmp"
  fi
fi
git -C "$HERE/src" checkout -q "$COMMIT"
# 1-line crash fix in call-haplotypes.pl (a gene with no minor-haplotype entry dereferenced undef and killed the script,
# dropping every gene sorted after it); makes the author's own homozygous else-branch reachable. See NOTES.md.
if git -C "$HERE/src" apply --check "$HERE/patches/call-haplotypes_undef_minor.patch" 2>/dev/null; then
  git -C "$HERE/src" apply "$HERE/patches/call-haplotypes_undef_minor.patch"
fi

mkdir -p "$HERE/ref"
for f in "$HERE"/src/reference/*; do
  [ -e "$HERE/ref/$(basename "$f")" ] || cp "$f" "$HERE/ref/"
done
"$ENV/bin/bowtie-inspect" -s "$HERE/ref/hla_nuc_nospace_filtered" | head -3
echo "hlaforest installed: env=$ENV code=$HERE/src@$COMMIT ref=$HERE/ref"
