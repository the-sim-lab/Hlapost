#!/usr/bin/env bash
#SBATCH --job-name=merkel_fetch
# Set the cluster-specific account locally.
# Set the cluster-specific qos locally.
#SBATCH --partition=hpg-default
#SBATCH --time=2-00:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=/data/lab/data/research/sc_benchmark/logs/merkel_fetch_%j.log
# GSE118056 (Paulson 2018, Merkel cell carcinoma, relapse tumour + PBMC, 10x 5' v1): SRA only (no ENA fastq),
# so prefetch + fasterq-dump with technical reads (R1 = barcode+UMI 26bp, R2 = cDNA 91bp).
set -euo pipefail
module load sra/3.2.1
O=/data/lab/data/research/sc_benchmark/data/merkel; cd $O
for r in SRR7692286 SRR7692287 SRR7692288 SRR7692289; do
  [ -s ${r}_done ] && continue
  prefetch --max-size 200G -O $O $r
  fasterq-dump --split-files --include-technical -e 8 -t $O/tmp -O $O $O/$r/$r.sra
  pigz -p 8 $O/${r}_*.fastq
  rm -rf $O/$r $O/tmp; date > ${r}_done; ls -la $O/${r}_*
done
echo FETCH_DONE
