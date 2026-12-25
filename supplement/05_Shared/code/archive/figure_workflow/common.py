from pathlib import Path
import os,sys,csv,collections
os.chdir(Path(__file__).resolve().parents[1])
T=Path('/data/archive/HLA/HLA_transfer_20261023')
S=T/'1_code_results_docs/sc_benchmark'
B=S.parent/'bulk_graph_benchmark'
D=T/'4_reference_db/arcashla/dat'
A=Path('/data/project')/'HLA_tool_benchmark_portable_20261108/analysis'
sets=[('GSE205796','sc_scores_GSE205796.tsv','hlapost_imp','gse205796_truth.tsv'),('GSE120221','gse120221_test/scores.tsv','hlapost_f11','gse120221/sc_truth.tsv'),('GSE324622','gse324622_test/scores.tsv','hlapost_f11','gse324622/sc_truth.tsv'),('Minervina','minervina_test/scores.tsv','hlapost_imp','minervina_truth.tsv')]
def rows(p):
 with open(p) as f:yield from csv.DictReader(f,delimiter='\t')
def sc():
 for ds,file,tool,truth in sets:
  for r in rows(S/'results'/file):
   if ds=='GSE120221' and r['individual']=='Q':continue
   if r['tool']==tool:r['tool']='hlapost'
   if r['tool'] in ['hlapost','optitype','arcashla']:yield ds,r
