#!/usr/bin/env bash
# Idempotent installer for seq2HLA 2.3 (bioconda package = the authors' original Python-2 release).
#
# Two conda prefixes are created:
#   hb_seq2hla        the tool itself (python 2.7, bowtie 1.1.2, R; seq2HLA + its bundled Bowtie1 indexes
#                     live in $prefix/share/seq2hla-2.3-1/, so nothing goes into tools/seq2hla/ref/)
#   hb_seq2hla_parse  plain python 3.11, used only as $ENV by bin/run_task.sh, which runs
#                     "$ENV/bin/python -I parse.py" -- python 2.7 has no -I flag, so parse.py cannot run in
#                     the tool env.
# Why not the GitHub master (15dc4ef, "Python 3 support")? That port has two bugs that break typing
# (see NOTES.md): allele 1 is always reported as "no", and a mis-indented loop calls R O(n^2) times
# (>10 min per locus even for 1000 read pairs). The bioconda 2.3 build is the published release.
#
# Usage: bash tools/seq2hla/install.sh     (HB_ENV_ROOT overrides the env root outside HiPerGator)
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=${HB_ENV_ROOT:-/data/lab/.conda/envs}
TOOL_ENV=$ROOT/hb_seq2hla
PARSE_ENV=$ROOT/hb_seq2hla_parse
mkdir -p "$ROOT"

if ! command -v conda >/dev/null 2>&1; then module load conda; fi

if [ -x "$TOOL_ENV/bin/seq2HLA" ]; then
  echo "[seq2hla] tool env exists: $TOOL_ENV"
else
  echo "[seq2hla] creating $TOOL_ENV"
  # exact versions first (env.yml, exported with --no-builds); fall back to the minimal spec
  conda env create -p "$TOOL_ENV" -f "$HERE/env.yml" ||
    { rm -rf "$TOOL_ENV"; conda create -y -p "$TOOL_ENV" --override-channels -c conda-forge -c bioconda seq2hla=2.3; }
fi

if [ -x "$PARSE_ENV/bin/python3" ]; then
  echo "[seq2hla] parse env exists: $PARSE_ENV"
else
  echo "[seq2hla] creating $PARSE_ENV"
  conda create -y -p "$PARSE_ENV" --override-channels -c conda-forge python=3.11
fi

# sanity checks (no internet needed at run time: indexes ship inside the package)
S2H=$(readlink -f "$TOOL_ENV/bin/seq2HLA")
test -s "$(dirname "$S2H")/references/ClassIWithoutNQex2-3.plus75.1.ebwt"
"$TOOL_ENV/bin/bowtie" --version | head -1
"$TOOL_ENV/bin/R" --version | head -1
"$PARSE_ENV/bin/python" -I -c 'import json, glob, sys; print("parse python", sys.version.split()[0])'
echo "[seq2hla] OK: $S2H"
