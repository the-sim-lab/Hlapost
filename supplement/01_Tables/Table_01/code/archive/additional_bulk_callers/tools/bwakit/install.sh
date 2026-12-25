#!/usr/bin/env bash
# Idempotent installer for bwa.kit 0.7.15 (Heng Li; run-bwamem -H = bwa-postalt + typeHLA).
# Downloads the official bwa.kit binary release into tools/bwakit/ref/bwa.kit, builds hs38DH with the kit's
# run-gen-ref and indexes it with the kit's bwa.  The bwa index needs ~5 GB RAM and ~1-2 h:
# run this script inside a SLURM job, e.g.
#   sbatch -A LAB_ACCOUNT --qos=LAB_ACCOUNT-b -p hpg-default -c 2 --mem=16G -t 8:00:00 tools/bwakit/install.sh
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
# under sbatch the script is copied to a spool dir: fall back to the kit path
[ -f "$HERE/run.sh" ] || HERE=/data/lab/data/HLA_tool_benchmark/tools/bwakit
REF=$HERE/ref
if [ -d /data/lab/.conda/envs ]; then ENV=/data/lab/.conda/envs/hb_bwakit
else ENV=${HB_ENV_ROOT:?set HB_ENV_ROOT}/hb_bwakit; fi
command -v conda >/dev/null 2>&1 || module load conda
# 1) conda env: bwa.kit ships static binaries (bwa, samtools, k8, seqtk, fermi2, ropebwt2, ...);
#    the env only supplies perl (run-bwamem, fermi2.pl), GNU make (fermi2 unitig makefile), python (parse.py).
if [ ! -x "$ENV/bin/python" ] || [ ! -x "$ENV/bin/make" ] || [ ! -x "$ENV/bin/perl" ]; then
  conda create -y -p "$ENV" -c conda-forge --override-channels python=3.10 perl make wget
fi
export PATH="$ENV/bin:$PATH"
mkdir -p "$REF"; cd "$REF"
# 2) bwa.kit 0.7.15 binary release (latest bwa.kit tarball on SourceForge; bwa 0.7.15-r1140)
TB=bwakit-0.7.15_x64-linux.tar.bz2
if [ ! -s $TB ]; then curl -fsSL --retry 3 -o $TB.tmp "https://sourceforge.net/projects/bio-bwa/files/bwakit/$TB/download"; mv $TB.tmp $TB; fi
[ -x bwa.kit/run-bwamem ] || tar xjf $TB
# 3) hs38DH via the kit's run-gen-ref. The NCBI path hard-coded in run-gen-ref (ftp://.../genomes/all/GCA_000001405.15_GRCh38/)
#    no longer exists and ftp is blocked here, so run an otherwise identical copy pointing at the current https location
#    of the same file (GCA_000001405.15_GRCh38_full_analysis_set.fna.gz).
if [ ! -s hs38DH.fa ] || [ ! -s hs38DH.fa.alt ]; then
  sed 's#ftp://ftp.ncbi.nlm.nih.gov/genomes/all/GCA_000001405.15_GRCh38/#https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/#' \
    bwa.kit/run-gen-ref > bwa.kit/run-gen-ref.https
  chmod +x bwa.kit/run-gen-ref.https
  rm -f hs38DH.fa
  bwa.kit/run-gen-ref.https hs38DH
  echo "hs38DH.fa: $(grep -c '^>' hs38DH.fa) sequences"
fi
# 4) bwa index (kit's bwa 0.7.15)
if [ ! -s hs38DH.fa.sa ]; then
  rm -f hs38DH.fa.{amb,ann,bwt,pac,sa}
  bwa.kit/bwa index hs38DH.fa
fi
# 5) export env
conda env export -p "$ENV" --no-builds > "$HERE/env.yml"
echo "bwakit install OK: ENV=$ENV REF=$REF"
