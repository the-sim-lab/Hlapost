#!/usr/bin/env bash
#SBATCH --job-name=g120_fetch
# Set the cluster-specific account locally.
# Set the cluster-specific qos locally.
#SBATCH --partition=hpg-default
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --array=1-25%6
#SBATCH --output=/data/lab/data/research/sc_benchmark/logs/g120_fetch_%A_%a.log
# GSE120221 (Oetjen 2018 bone marrow, 10x 3' v2) with cell barcodes: the SRA FASTQs are BAM-derived and carry no
# CB/UMI, but ENA keeps the submitted Cell Ranger BAMs (+ .bai). Only the MHC class I region is fetched remotely
# (6:29.6-31.6 Mb: HLA-F/-G/-H/-A/-J/-L/-E/-C/-B, MICA/B), converted to the shared sc read format
# (<read id>_<CB>_<UMI>, cDNA read), then the same bwa membership rule as sc_extract.sh is applied, once with the
# CDS-only reference (as the frozen benchmark) and once with the UTR reference (v10). Reads Cell Ranger left
# unmapped or placed outside the region are not recovered (quantified separately against the full SRA FASTQ).
# Cells: the author-filtered barcodes of each GSM (GEO). Task i = line i+1 of truth/test/gse120221/runs.tsv.
# Output data/hla_reads/G120_<label>.hla.fastq.gz, G120u_<label>.hla.fastq.gz, data/g120/<label>.cells.txt
set -euo pipefail
S=/data/lab/data/research/sc_benchmark; E=/data/lab/.conda/envs/bulk_benchmark/bin
REFS=/data/lab/data/research/bulk_graph_benchmark/references
row=$(awk -F'\t' -v n=$((SLURM_ARRAY_TASK_ID + 1)) 'NR==1{for(i=1;i<=NF;i++)h[$i]=i} NR==n{print $h["run_accession"]"\t"$h["sample_label"]"\t"$h["gsm"]}' $S/truth/test/gse120221/runs.tsv)
run=$(cut -f1 <<< "$row"); lab=$(cut -f2 <<< "$row"); gsm=$(cut -f3 <<< "$row")
ftp=$(awk -F'\t' -v r=$run 'NR==1{for(i=1;i<=NF;i++)h[$i]=i} $1==r{print $h["submitted_ftp"]}' $S/truth/test/PRJNA492227_ena.tsv)
bam=http://$(tr ';' '\n' <<< "$ftp" | grep '\.bam$'); bai=http://$(tr ';' '\n' <<< "$ftp" | grep '\.bai$')
O=$S/data/g120; mkdir -p $O; cd $O
echo "$run $lab $gsm $bam"
# 1) author-filtered cell barcodes
curl -sf --retry 5 -o $lab.barcodes.tsv.gz "https://ftp.ncbi.nlm.nih.gov/geo/samples/${gsm:0:7}nnn/$gsm/suppl/${gsm}_barcodes_$lab.tsv.gz"
zcat $lab.barcodes.tsv.gz | sed 's/-1$//' > $lab.cells.txt
# 2) remote region fetch (EBI FTP over http drops connections: retry the whole region); skipped on a rerun
#    whose region reads are already complete (OOM in step 4)
if [ -s $lab.mhc.bam ] && [ -s $lab.mhc.fq.gz ] && gzip -t $lab.mhc.fq.gz 2>/dev/null; then echo "reuse region reads"; else
for a in 1 2 3 4 5 6; do
  if $E/samtools view -b -F 256 -o $lab.mhc.tmp.bam "$bam##idx##$bai" 6:29600000-31600000 2> $lab.fetch.err \
     && $E/samtools quickcheck $lab.mhc.tmp.bam; then mv $lab.mhc.tmp.bam $lab.mhc.bam; break; fi
  echo "attempt $a failed: $(tail -1 $lab.fetch.err)"; sleep $((60 * a))
done
[ -s $lab.mhc.bam ] || { echo "FETCH_FAILED $lab"; exit 1; }
rm -f $(basename $bai)   # remote index cached by htslib
# 3) shared read format: cDNA read named <qname>_<CB>_<UMI> (corrected CB without -1, corrected UMI)
$E/samtools fastq -T CB,UB $lab.mhc.bam 2>/dev/null | awk 'NR%4==1{cb=""; ub=""; for(i=2;i<=NF;i++){if($i~/^CB:Z:/)cb=substr($i,6); if($i~/^UB:Z:/)ub=substr($i,6)}
  sub(/-1$/,"",cb); keep=(cb!="" && ub!=""); if(keep) print $1"_"cb"_"ub; next} keep' | gzip -c > $lab.mhc.fq.gz
fi
echo "region reads with CB+UMI: $(( $(zcat $lab.mhc.fq.gz | wc -l) / 4 ))"
# 4) same membership rule as sc_extract.sh (keep a read if it aligns anywhere on the candidate reference)
for v in G120:candidates_ABC.fasta G120u:candidates_ABC_utr3.fasta; do p=${v%%:*}; ref=$REFS/${v##*:}
  $E/bwa mem -t 4 -v 1 $ref $lab.mhc.fq.gz 2>/dev/null | $E/samtools view -F 2308 - 2>/dev/null | cut -f1 | uniq > $p.$lab.ids
  zcat $lab.mhc.fq.gz | awk 'NR==FNR{w["@"$1]=1; next} FNR%4==1{k=($1 in w)} k' $p.$lab.ids - | gzip -c > $S/data/hla_reads/${p}_$lab.hla.fastq.gz
  echo "$p: $(wc -l < $p.$lab.ids) HLA-candidate reads"; rm -f $p.$lab.ids
done
echo G120_DONE
