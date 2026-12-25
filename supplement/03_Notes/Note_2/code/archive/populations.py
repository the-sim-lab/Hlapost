from pathlib import Path
import csv,collections
b=Path(__file__).resolve().parent
root=Path('/data/archive/HLA_MAGE')
with (root/'accession_list/MAGE_196_used_runs.tsv').open() as f:
 groups={r['sample_id']:r['population'] for r in csv.DictReader(f,delimiter='\t')}
stats=collections.defaultdict(lambda: [set(),0,0,0,0,0]); total=collections.Counter()
with (root/'results/final_g/predictions_all.tsv').open() as f:
 for r in csv.DictReader(f,delimiter='\t'):
  if r['tool']!='hlapost':continue
  sample=r['individual'].removeprefix('MAGE_'); group=groups[sample]
  level='full' if r['cond']=='full' else r['level'];x=stats[group,level];x[0].add(sample)
  k=int(r['score']);x[1]+=1;x[2]+=k;x[3]+=int(k==2)
  if float(r['posterior'])>=.99:x[4]+=1;x[5]+=(k<2)
  total[level]+=1
levels=['full','20000','5000','2000','1000','500','200','100']
assert len(groups)==196 and len(stats)==13*8 and total['full']==588 and total['100']==1176
assert sum(x[4] for x in stats.values())==8150 and sum(x[5] for x in stats.values())==140
with (b/'drive-evidence/mage-population-results.tsv').open('w') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['population','input_HLA_pairs','donors','locus_records','matched_G_group_copies','reference_copies','allele_accuracy_pct','exact_G_group_genotypes','loci_at_posterior_ge_0.99','incorrect_within_threshold'])
 for group in sorted(set(groups.values())):
  for n in levels:
   donors,loci,matches,exact,retained,wrong=stats[group,n]
   assert loci==len(donors)*(3 if n=='full' else 6)
   w.writerow([group,n,len(donors),loci,matches,2*loci,round(50*matches/loci,4),exact,retained,wrong])
print('13 population codes; 104 population-by-input rows; recombined posterior counts match the paper.')
