#!/usr/bin/env bash
# Idempotent installer for RNA2HLA (Chelysheva et al., Brief Bioinform 2021; https://github.com/Chelysheva/RNA2HLA, MIT).
# Creates conda env hb_rna2hla with the versions pinned in the repo's RNA2HLA_env.yml (v1.2) and clones the repo
# (code + bundled bowtie indexes in references/) at a fixed commit into tools/rna2hla/ref/RNA2HLA.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
ENV_ROOT=${HB_ENV_ROOT:-/data/lab/.conda/envs}
ENV=$ENV_ROOT/hb_rna2hla
COMMIT=59768882015696aa7ed26bca59de5a0050a70954   # master HEAD 2026-09-10 (v1.2 tag = bf9fdf7 + README edit)

if [ ! -x "$ENV/bin/bowtie" ] || [ ! -x "$ENV/bin/R" ]; then
  conda create -y -p "$ENV" --override-channels -c conda-forge -c bioconda \
    python=3.7 numpy=1.21.6 pandas=1.3.5 biopython=1.79 'r-base>=4.0' bowtie=1.3.1
fi

mkdir -p "$HERE/ref"
if [ ! -d "$HERE/ref/RNA2HLA/.git" ]; then
  git clone https://github.com/Chelysheva/RNA2HLA.git "$HERE/ref/RNA2HLA"
fi
git -C "$HERE/ref/RNA2HLA" fetch -q origin || true
git -C "$HERE/ref/RNA2HLA" checkout -q "$COMMIT"

# sanity
"$ENV/bin/bowtie" --version | head -1
"$ENV/bin/python" -c "import Bio, numpy, pandas; print('python ok', Bio.__version__, numpy.__version__, pandas.__version__)"
ls "$HERE/ref/RNA2HLA/references/ClassIWithoutNQex2-3.plus75.1.ebwt" >/dev/null
[ -f "$HERE/env.yml" ] || conda env export -p "$ENV" --no-builds > "$HERE/env.yml"
echo "rna2hla install OK"
