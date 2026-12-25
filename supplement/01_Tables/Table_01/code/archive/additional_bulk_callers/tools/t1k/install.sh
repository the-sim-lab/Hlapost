#!/usr/bin/env bash
# Idempotent installer for T1K (https://github.com/mourisl/T1K) in the HLA tool benchmark kit.
#   1. conda env  : $HB_ENV_ROOT/hb_t1k (default /data/lab/.conda/envs/hb_t1k) with python3, perl, gcc/g++, make, zlib
#   2. source     : tools/t1k/src  = git clone at pinned commit $T1K_COMMIT, compiled with the env's compilers
#   3. binaries   : tools/t1k/bin  = run-t1k + fastq-extractor/genotyper/analyzer/bam-extractor + t1k-build.pl helpers
#   4. reference  : tools/t1k/ref/hlaidx/hlaidx_{rna,dna}_seq.fa built by t1k-build.pl from IPD-IMGT/HLA $IMGT_RELEASE hla.dat
# Re-running skips every step whose output already exists (delete the output to redo a step).
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
T1K_COMMIT=9f09f4dccee4e7501b98a4e822943c0fb26a4e25          # T1K v1.0.10-r263 (upstream HEAD on 2026-11-07)
IMGT_BRANCH=3660                                             # ANHIG/IMGTHLA branch for release 3.66.0 (2026-10-14)
IMGT_RELEASE=3.66.0
if [ -d /data/lab ]; then ENV_ROOT=${HB_ENV_ROOT:-/data/lab/.conda/envs}; else ENV_ROOT=${HB_ENV_ROOT:?set HB_ENV_ROOT}; fi
ENV=$ENV_ROOT/hb_t1k

# 1. conda env
if [ ! -x "$ENV/bin/python" ]; then
  command -v conda >/dev/null 2>&1 || module load conda
  if [ -f "$HERE/env.yml" ]; then
    conda env create -p "$ENV" -f "$HERE/env.yml" -y
  else
    conda create -y -p "$ENV" --override-channels -c conda-forge python=3.11 perl make gcc gxx zlib curl
  fi
fi
export PATH="$ENV/bin:$PATH"

# 2. source at pinned commit
if [ ! -d "$HERE/src/.git" ]; then
  git clone https://github.com/mourisl/T1K.git "$HERE/src"
fi
( cd "$HERE/src" && git -c advice.detachedHead=false checkout -q "$T1K_COMMIT" )

# 3. compile (env compilers + env zlib, rpath so the binaries find the env's libstdc++/libz at run time)
if [ ! -x "$HERE/bin/genotyper" ]; then
  ( cd "$HERE/src"
    export CPATH="$ENV/include" LIBRARY_PATH="$ENV/lib"
    make CC="$ENV/bin/gcc" CXX="$ENV/bin/g++" \
         LINKFLAGS="-lpthread -lz -Wl,-rpath,$ENV/lib" )
  mkdir -p "$HERE/bin"
  for f in run-t1k fastq-extractor genotyper analyzer bam-extractor t1k-build.pl ParseDatFile.pl AddGeneCoord.pl t1k-merge.py t1k-copynumber.py; do
    cp -p "$HERE/src/$f" "$HERE/bin/"
  done
fi

# 4. HLA reference from a pinned IPD-IMGT/HLA release (t1k-build.pl --download would fetch whatever is current on EBI)
R=$HERE/ref
if [ ! -s "$R/hlaidx/hlaidx_rna_seq.fa" ]; then
  mkdir -p "$R/imgt_$IMGT_RELEASE" "$R/hlaidx"
  curl -fsSL -o "$R/imgt_$IMGT_RELEASE/hla.dat.zip" "https://raw.githubusercontent.com/ANHIG/IMGTHLA/$IMGT_BRANCH/hla.dat.zip"
  curl -fsSL -o "$R/imgt_$IMGT_RELEASE/release_version.txt" "https://raw.githubusercontent.com/ANHIG/IMGTHLA/$IMGT_BRANCH/release_version.txt"
  grep -q "IPD-IMGT/HLA $IMGT_RELEASE" "$R/imgt_$IMGT_RELEASE/release_version.txt"
  "$ENV/bin/python" -c "import zipfile,sys; zipfile.ZipFile(sys.argv[1]).extract('hla.dat', sys.argv[2])" \
      "$R/imgt_$IMGT_RELEASE/hla.dat.zip" "$R/imgt_$IMGT_RELEASE"
  perl "$HERE/bin/t1k-build.pl" -d "$R/imgt_$IMGT_RELEASE/hla.dat" -o "$R/hlaidx" --prefix hlaidx
  rm -f "$R/imgt_$IMGT_RELEASE/hla.dat"     # keep only the zip (+ release_version.txt)
  echo "IPD-IMGT/HLA $IMGT_RELEASE (ANHIG/IMGTHLA branch $IMGT_BRANCH)" > "$R/hlaidx/IMGT_RELEASE"
fi
echo "T1K install OK: env=$ENV commit=$T1K_COMMIT ref=$R/hlaidx/hlaidx_rna_seq.fa ($(grep -c '^>' "$R/hlaidx/hlaidx_rna_seq.fa") alleles)"
