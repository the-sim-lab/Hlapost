#!/usr/bin/env bash
#SBATCH --job-name=hb_hlapers_install
# Set the cluster-specific account locally.
# Set the cluster-specific qos locally.
#SBATCH --partition=hpg-default
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --output=/data/lab/data/HLA_tool_benchmark/logs/%x_%j.log
# Idempotent installer for HLApers (STAR-Salmon pipeline).
# Run as a batch job (index building needs ~1-2 h and tens of GB RAM):
#   sbatch tools/hlapers/install.sh            (HiPerGator; adjust #SBATCH lines elsewhere)
#   bash   tools/hlapers/install.sh            (any machine with conda + internet)
# Steps (each skipped if already done):
#   1. code: HLApers @ pinned commit, hlaseqlib (R helper package) @ pinned commit -> src/
#   2. conda env (prefix below) with R + Biostrings + tidyverse pieces, STAR, Salmon, samtools, seqtk; R CMD INSTALL hlaseqlib
#   3. data: IPD-IMGT/HLA alignments (release branch) + Gencode transcripts/GTF -> ref/
#   4. hlapers prepare-ref  -> ref/hladb/{transcripts_MHC_HLAsupp.fa,...}
#   5. hlapers index        -> ref/index/STARMHC   (STAR genome of MHC transcripts + IMGT alleles)
set -euo pipefail
if [ -n "${SLURM_JOB_ID:-}" ] && [ -f "/data/lab/data/HLA_tool_benchmark/tools/hlapers/install.sh" ]; then
  HERE=/data/lab/data/HLA_tool_benchmark/tools/hlapers   # sbatch copies the script, so $0 is not usable
else
  HERE=$(cd "$(dirname "$0")" && pwd)
fi
HERE=${HB_HLAPERS_DIR:-$HERE}
THREADS=${SLURM_CPUS_PER_TASK:-8}

HLAPERS_COMMIT=f3a16caa7f6272336ba1cef806918baf3abe5e88     # genevol-usp/HLApers, branch Latest, 2021-03-16
HLASEQLIB_COMMIT=0bc35620131e2188a240720802c6399ab1e8ab40   # genevol-usp/hlaseqlib v0.0.3, 2022-08-19
IMGT_BRANCH=3660                                            # IPD-IMGT/HLA release 3.66.0 (2026-10-14)
GENCODE=37                                                  # Gencode v37 (GRCh38), as in the HLApers README example

if [ -d /data/lab/.conda/envs ]; then ENV=/data/lab/.conda/envs/hb_hlapers
else ENV=${HB_ENV_ROOT:?set HB_ENV_ROOT}/hb_hlapers; fi

mkdir -p "$HERE/src" "$HERE/ref"
cd "$HERE"

# ---- 1. code -------------------------------------------------------------------------------------------------------
clone_pinned() {  # url dir commit
  if [ ! -d "$2/.git" ]; then git clone -q "$1" "$2"; fi
  git -C "$2" fetch -q origin || true
  git -C "$2" checkout -q "$3"
}
clone_pinned https://github.com/genevol-usp/HLApers.git   src/HLApers   "$HLAPERS_COMMIT"
clone_pinned https://github.com/genevol-usp/hlaseqlib.git src/hlaseqlib "$HLASEQLIB_COMMIT"

# ---- 2. conda env ----------------------------------------------------------------------------------------------------
if command -v module >/dev/null 2>&1; then module load conda >/dev/null 2>&1 || true; fi
if [ ! -x "$ENV/bin/STAR" ] || [ ! -x "$ENV/bin/Rscript" ]; then
  conda create -y -p "$ENV" --override-channels -c conda-forge -c bioconda --strict-channel-priority \
    python=3.12 r-base=4.4 bioconductor-biostrings r-dplyr=1.1.4 r-purrr r-readr r-tidyr r-tibble r-stringr \
    r-stringdist r-magrittr star=2.7.11b salmon=1.10.3 samtools seqtk
fi
# hlaseqlib::hla_genotype calls dplyr::group_indices(df, ...), which is DEFUNCT (hard error) in dplyr >= 1.2;
# dplyr 1.1.4 still accepts it with a deprecation warning. Keep the pin even on re-runs of an existing env.
if [ "$("$ENV/bin/Rscript" -e 'cat(as.character(packageVersion("dplyr")))' 2>/dev/null)" != "1.1.4" ]; then
  conda install -y -p "$ENV" --override-channels -c conda-forge -c bioconda --strict-channel-priority r-dplyr=1.1.4
fi
if ! "$ENV/bin/Rscript" -e 'suppressMessages(library(hlaseqlib))' >/dev/null 2>&1; then
  "$ENV/bin/R" CMD INSTALL src/hlaseqlib
fi
export PATH="$ENV/bin:$PATH"

# ---- 3. reference data -----------------------------------------------------------------------------------------------
IMGT=ref/IMGTHLA
if [ ! -s "$IMGT/alignments/A_nuc.txt" ]; then
  rm -rf "$IMGT"
  GIT_LFS_SKIP_SMUDGE=1 git clone -q --depth 1 --filter=blob:none --sparse -b "$IMGT_BRANCH" \
    https://github.com/ANHIG/IMGTHLA.git "$IMGT"
  git -C "$IMGT" sparse-checkout set alignments wmda
  git -C "$IMGT" rev-parse HEAD > ref/IMGTHLA_commit.txt
fi
GC=ref/gencode
mkdir -p "$GC"
for f in gencode.v$GENCODE.transcripts.fa.gz gencode.v$GENCODE.annotation.gtf.gz; do
  if [ ! -s "$GC/$f" ]; then
    wget -q -O "$GC/$f.part" "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_$GENCODE/$f"
    mv "$GC/$f.part" "$GC/$f"
  fi
done
( cd "$GC" && md5sum gencode.v$GENCODE.*.gz > md5sums.txt )

# ---- 4. hlapers prepare-ref ------------------------------------------------------------------------------------------
HLADB=ref/hladb
if [ ! -s "$HLADB/transcripts_MHC_HLAsupp.fa" ]; then
  src/HLApers/hlapers prepare-ref -t "$GC/gencode.v$GENCODE.transcripts.fa.gz" \
    -a "$GC/gencode.v$GENCODE.annotation.gtf.gz" -i "$IMGT" -o "$HLADB"
fi

# ---- 5. hlapers index (STAR-Salmon pipeline) -------------------------------------------------------------------------
if [ ! -s ref/index/STARMHC/SA ]; then
  rm -rf ref/index/STARMHC
  src/HLApers/hlapers index -t "$HLADB/transcripts_MHC_HLAsupp.fa" -p "$THREADS" -o ref/index/STARMHC
fi

{ echo "HLApers $HLAPERS_COMMIT"; echo "hlaseqlib $HLASEQLIB_COMMIT"
  echo "IMGT $(grep -m1 '^# version' "$IMGT/alignments/A_nuc.txt" | sed 's/# version: //') (branch $IMGT_BRANCH, commit $(cat ref/IMGTHLA_commit.txt 2>/dev/null))"
  echo "Gencode v$GENCODE"
  echo "IMGT sequences in index: $(grep -c '^>IMGT_' "$HLADB/transcripts_MHC_HLAsupp.fa")"
  echo "non-HLA MHC transcripts in index: $(grep '^>' "$HLADB/transcripts_MHC_HLAsupp.fa" | grep -vc '^>IMGT_')"
  echo "MHC coords: $(cat "$HLADB/mhc_coords.txt")"; } > ref/VERSIONS.txt
cat ref/VERSIONS.txt
conda env export -p "$ENV" --no-builds > "$HERE/env.yml" 2>/dev/null || true
echo "hlapers install OK"
