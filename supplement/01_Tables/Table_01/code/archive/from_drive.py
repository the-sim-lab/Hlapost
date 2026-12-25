from pathlib import Path
import re,csv,hashlib,shutil,subprocess,sys
b=Path(__file__).resolve().parent
v=Path('/data/archive')
e=b/'drive-evidence'
e.mkdir(exist_ok=True)
tools=b/'additional_bulk_callers/tools'
versions={'bwakit':'bwa.kit 0.7.15','hisatgenotype':'HISAT-genotype af9e322721052edc46ac1a5f4a8869dc6086ac75','hlaforest':'HLAforest 75edb464d27d265f45f380b401111e2f32c60d56','hlaminer':'HLAminer 1.4, 64b80df767bcb1628dffce20dbdb0e7cf9406669','hlapers':'HLApers f3a16caa7f6272336ba1cef806918baf3abe5e88','hlaprofiler':'HLAProfiler 1.0.5','hlavbseq':'HLAVBSeq.r1.jar, MD5 fcddde91f3934fb7c5ee5df5c4c8c500, v2 reference','rna2hla':'RNA2HLA v1.2 lineage, 59768882015696aa7ed26bca59de5a0050a70954','seq2hla':'seq2HLA 2.3','t1k':'T1K v1.0.10-r263, 9f09f4dccee4e7501b98a4e822943c0fb26a4e25'}
lines=['Version identifiers and invocations in the expanded bulk comparison.','The following are archival command listings. Variables refer to the kit environment and input paths. HLA-HD had no scored runs.','','Primary callers (archived arguments, local paths omitted):','OptiType 1.5.0 (bulk): optitype run -i R1.fq R2.fq --rna --solver glpk --threads 2 -o OUTPUT','OptiType (single-cell): optitype run -i cDNA.fq --rna --solver glpk --threads 2 -o OUTPUT','arcasHLA (bulk): arcasHLA genotype R1 R2 -g A,B,C -o OUTPUT -t 2','arcasHLA (single-cell): arcasHLA genotype cDNA --single -g A,B,C -o OUTPUT -t 2','The exact arcasHLA software revision is not identified in the frozen driver.']
for name,version in versions.items():
 text=(tools/name/'run.sh').read_text()
 assert not re.search(r'/(?:blue|Users)/',text)
 lines+=['',version,text]
(e/'caller-commands.txt').write_text('\n'.join(lines))
