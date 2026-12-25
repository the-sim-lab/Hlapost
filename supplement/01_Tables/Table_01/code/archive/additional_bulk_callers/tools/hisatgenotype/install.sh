#!/usr/bin/env bash
# Idempotent installer for HISAT-genotype 1.3.x (repo commit af9e322, VERSION file says 1.3.2; HISAT2 submodule 4a411a9).
#
# HiPerGator (default): reuse the already-built install -- ref/hisat-genotype becomes a symlink to
#   $HG_REUSE_DIR (default /data/lab/data/research/repos/HISAT-genotype, 19 GB incl. indexes) and
#   tool.env uses the existing env baseline_hisatgenotype. Nothing is rebuilt.
# Elsewhere (HG_REUSE_DIR missing, or HG_FRESH=1): builds everything from scratch, ~25 GB disk, internet needed once:
#   1. conda env $HB_ENV_ROOT/hb_hisatgenotype (python 3.10 + samtools; HISAT-genotype's python code is stdlib-only)
#   2. git clone hisat-genotype into ref/hisat-genotype, checkout af9e322, init the hisat2 submodule, make
#      (system gcc/g++/make; any C++11 compiler works; gcc 11 gives only deprecation warnings)
#   3. ref/hisat-genotype/indicies/:
#      - genotype_genome_20180128.tar.gz (6.36 GB; whole-genome + HLA graph index used for the read-extraction step
#        that hisatgenotype runs by default on FASTQ input) from ftp.ccb.jhu.edu
#      - hisatgenotype_db (git clone, IMGT/HLA 3.26.0) + hla.graph.* index, built automatically by the first
#        hisatgenotype call; that call also auto-downloads the HISAT2 grch38 index (4.2 GB) from ftp.ccb.jhu.edu.
#        We trigger it with the repo's own synthetic self-test (devel/pre-int_test.sh, first line).
#   Run the build ONCE, uninterrupted, never two installs at the same time: two concurrent hisat2-build processes
#   writing indicies/hla.graph.*.ht2 corrupt the index (symptom: hisat2-align SEGV, truncated .report).
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=${HB_ENV_ROOT:-/data/lab/.conda/envs}
REUSE_DIR=${HG_REUSE_DIR:-/data/lab/data/research/repos/HISAT-genotype}
REUSE_ENV=${HG_REUSE_ENV:-/data/lab/.conda/envs/baseline_hisatgenotype}
HG_COMMIT=af9e322721052edc46ac1a5f4a8869dc6086ac75
HG=$HERE/ref/hisat-genotype
mkdir -p "$HERE/ref"

if ! command -v conda >/dev/null 2>&1; then module load conda 2>/dev/null || true; fi

if [ "${HG_FRESH:-0}" != 1 ] && [ -d "$REUSE_DIR/indicies" ] && [ -x "$REUSE_ENV/bin/python" ]; then
  # ---------------- reuse (HiPerGator) ----------------
  [ -e "$HG" ] || ln -s "$REUSE_DIR" "$HG"
  ENVP=$REUSE_ENV
  echo "[hisatgenotype] reusing $REUSE_DIR and $REUSE_ENV"
else
  # ---------------- fresh build ----------------
  ENVP=$ROOT/hb_hisatgenotype
  if [ ! -x "$ENVP/bin/samtools" ]; then
    conda env create -p "$ENVP" -f "$HERE/env.yml" ||
      { rm -rf "$ENVP"; conda create -y -p "$ENVP" --override-channels -c conda-forge -c bioconda python=3.10 samtools=1.24; }
  fi
  if [ ! -x "$HG/hisat2/hisat2-align-s" ]; then
    [ -d "$HG/.git" ] || git clone https://github.com/DaehwanKimLab/hisat-genotype.git "$HG"
    git -C "$HG" checkout -q "$HG_COMMIT"
    git -C "$HG" submodule update --init      # DaehwanKimLab/hisat2 @ 4a411a92213a5dd0a56e5f528bc994a7d831c3a7
    make -C "$HG/hisat2" -j"${THREADS:-8}"
  fi
  mkdir -p "$HG/indicies"
  if [ ! -s "$HG/indicies/genotype_genome.8.ht2" ]; then
    ( cd "$HG/indicies" &&
      wget -c ftp://ftp.ccb.jhu.edu/pub/infphilo/hisat-genotype/data/genotype_genome_20180128.tar.gz &&
      tar -xzf genotype_genome_20180128.tar.gz && rm -f genotype_genome_20180128.tar.gz )
  fi
  if [ ! -s "$HG/indicies/hla.graph.8.ht2" ]; then
    pgrep -u "$USER" -f hisat2-build >/dev/null && { echo "hisat2-build already running; refusing to race" >&2; exit 1; }
    ( cd "$HG/indicies" && PATH="$ENVP/bin:$HG:$HG/hisat2:$PATH" PYTHONPATH="$HG/hisatgenotype_modules" \
        "$ENVP/bin/python" "$HG/hisatgenotype" --base hla --locus-list A -p "${THREADS:-8}" \
        --debug "basic,test_size:5,set_seed:101" --out-dir hg_test1_basic > build_hla_index.log 2>&1 )
  fi
fi

# ---------------- checks ----------------
for f in genotype_genome.1.ht2 genotype_genome.8.ht2 hla.graph.1.ht2 hla.graph.8.ht2 hla_backbone.fa hla.snp hla.haplotype hla.link hla.allele hla.partial hla.locus; do
  test -s "$HG/indicies/$f" || { echo "missing $HG/indicies/$f" >&2; exit 1; }
done
PATH="$ENVP/bin:$HG:$HG/hisat2:$PATH" PYTHONPATH="$HG/hisatgenotype_modules" "$HG/hisatgenotype" --help | head -1
if [ "$ENVP" = "$ROOT/hb_hisatgenotype" ]; then
  echo "[hisatgenotype] OK (env $ENVP is picked up by tool.env automatically)"
else
  echo "[hisatgenotype] OK (env $ENVP)"
fi
