from pathlib import Path
import csv, json, re, collections, sys, os, gzip
from collections import defaultdict,Counter
from concurrent.futures import ThreadPoolExecutor
W=Path('work/sup_release'); T=Path('/data/archive'); sc=T/'HLA/HLA_transfer_20261023/1_code_results_docs/sc_benchmark/results'
a=Path('/data/project')/'HLA_tool_benchmark_portable_20261108/analysis'
adv=Path('outputs/Advisor_tests/raw')
W.mkdir(parents=True,exist_ok=True)
def rd(p):
 with open(p,encoding='utf-8-sig') as f:yield from csv.DictReader(f,delimiter='\t')
def wr(p,cols,rows):
 with open(W/p,'w',newline='') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(cols.split());w.writerows(rows)
sets=[('GSE205796','sc_scores_GSE205796.tsv','hlapost_imp'),('GSE120221','gse120221_test/scores.tsv','hlapost_f11'),('GSE324622','gse324622_test/scores.tsv','hlapost_f11'),('Minervina','minervina_test/scores.tsv','hlapost_imp')]
def key(r):return tuple(r[k] for k in 'dataset sample condition'.split())
def main():
 support={key(r):r for r in rd(adv/'support.tsv')}
 post={key(r)+(r['locus'],):r['original_posterior'] for r in rd(adv/'archive.tsv')}
 rec=[];tim={};samples={};sources=defaultdict(set);idmap={}
 for ds,file,h in sets:
  for r in rd(sc/file):
   if ds=='GSE120221' and r['individual']=='Q' or r['tool'] not in [h,'optitype','arcashla']:continue
   s,d,c,l,t=r['sample'],r['individual'],r['condition'],r['locus'],r['tool']; k=(ds,s,c)
   samples[(ds,s)]=d;sources[ds].add(d)
   v=support[k]['objective'] if t=='optitype' else support[k][l] if t=='arcashla' else post[k+(l,)]
   rec.append([ds,d,c,l,'hlapost' if t==h else t,int(r['call']!='NO_CALL'),r['score_g'],v])
   if l=='A':tim[ds,s,c,t]=None
  print(ds,len(sources[ds]),flush=True)
 pattern=re.compile(r'^(\S+) (\S+) (\S+) exit=(\d+) wall=(\S*)')
 def status(k):
  ds,s=k
  ret={}
  for ln in (sc/s/'task_status.txt').read_text().splitlines():
   m=pattern.match(ln)
   if not m:continue
   x,c,t,ex,w=m.groups()
   if (ds,x,c,t) in tim:ret[ds,x,c,t]=[ex,w if ex=='0' else '']
  return ret
 with ThreadPoolExecutor(max_workers=4) as ex:
  for R in ex.map(status,samples):tim.update(R)
 print('timing', len(tim),sum(v is None for v in tim.values()),flush=True)
 tims=[[ds,samples[ds,s],c,t if t in ['optitype','arcashla'] else 'hlapost',*(v or ['unknown',''])] for (ds,s,c,t),v in tim.items()]
 for fil in sorted((a/'existing_predictions').glob('*predictions_all.tsv')):
  ds='MAGE' if fil.name.startswith('mage') else 'GEUVADIS'
  for r in rd(fil):
   s,c,t,l=r['sample'],r['cond'],r['tool'],r['locus'];samples[ds,s]=s;sources[ds].add(s)
   sup=support[ds,s,c]
   v=sup['objective'] if t=='optitype' else sup[l] if t=='arcashla' else r['posterior']
   rec.append([ds,s,c,l,t,int(r['call']!='NO_CALL'),r['score'],v])
   if l=='A':tims.append([ds,s,c,t,r['exit'],r['wall_s']])
 for r in rd(a/'scores_long.tsv'):
  if r['tool'] in ['hlapost','arcashla','optitype']:continue
  ds='MAGE' if r['set'].startswith('mage') else 'GEUVADIS'
  s=r['sample'];assert s in sources[ds],(ds,s)
  rec.append([ds,s,r['cond'],r['locus'],r['tool'],int(r['call']!='NO_CALL'),r['score_g'],''])
 def ix(ds,d):return 'D%03d'%(sorted(sources[ds]).index(d)+1)
 ids={(ds,d):ix(ds,d) for ds,x in sources.items() for d in x}
 print('scores',len(rec),len(tims),len(ids),flush=True)
 for name,cols,data in [('scored_loci.tsv','cohort donor condition locus tool called matches support',rec),('runs.tsv','cohort donor condition tool exit elapsed_s',tims)]:
  wr(name,cols,([ds,ids[ds,d],*rest] for ds,d,*rest in sorted(data)))
 ov=defaultdict(set)
 for r in rd('work/audit_sc/donor_overlap.tsv'):
  if r['cohort_a'] in ('GSE205796','GSE324622'):
   for d in filter(None,r['shared_ids'].split(',')):ov[r['cohort_a'],d].add(r['cohort_b'])
 wr('eligibility.tsv','cohort donor provided hla_positive GEUVADIS MAGE bulk_dev test_C sc_dev',sorted([r['dataset'],ids[r['dataset'],r['individual']],r['provided'],r['hla_positive'],*[int(b in ov[r['dataset'],r['individual']]) for b in ('GEUVADIS','MAGE','Bulk development','Bulk test-C','SC development')]] for r in rd('work/audit_sc/barcode_retention.tsv')))
 wr('sc_prior.tsv','cohort donor condition locus changed freq_matches uniform_matches',sorted([r['dataset'],ids[r['dataset'],r['donor']],r['condition'],r['locus'],int(r['freq']!=r['flat']),r['score'],r['score_flat']] for r in rd(adv/'fixed.tsv')))
 for f in adv.glob('*.coverage.tsv'):
  data=list(rd(f));cols=list(data[0])
  for r in data:
   ds=r['dataset'];s=r['sample'];r['sample']=ids[ds,samples[ds,s]]
  wr(f.name,' '.join(cols),[list(r.values()) for r in data])
def mixtures():
 base=T/'HLA_beta_allele_fraction/simulation_1440'
 observed={(x['mix'],x['cond']):x['observed'] for x in json.load(open('work/audit_sim/realized_extreme.json'))}
 ori={(r['mix'],r['cond']):r for r in rd(base/'per_mixture_with_arcas.tsv')}
 pairs={x:i+1 for i,x in enumerate(sorted(set(k[0] for k in ori)))}
 def one(r):
  k=(r['mix'],r['cond']);l=r['locus'];v=ori[k]
  p=base/'hlapost_runs'/k[0]/k[1];x=json.loads((p/'called.json').read_text()).get(l,{})
  b=json.loads((p/'given.json').read_text())[l]['beta']
  vals=[b['beta_median'],*b['ci95']]
  assert max(abs(x-float(v[j])) for x,j in zip(vals,['est','lo','hi']))<1e-12,(k,vals,v)
  assert abs(float(r['beta_true'])-float(v['beta_true']))<1e-12
  truth=(r['allele_a'],r['allele_b']);call=x.get('call_allele') or x.get('call',[])
  exact=int(sorted(call)==sorted(truth));lo=hi=''
  if exact and x.get('beta'):
   lo,hi=x['beta']['ci95']
   if x['beta']['allele_a']!=truth[0]:lo,hi=1-hi,1-lo
  return ['P%02d'%pairs[k[0]],l,r['seed'],r['depth'],r['beta_target'],r['beta_true'],*vals,v['informative'],v['naive'],v['arcas'],exact,lo,hi,observed.get(k,'')]
 with ThreadPoolExecutor(max_workers=4) as ex:
  data=list(ex.map(one,rd(base/'mixture_manifest.tsv')))
 assert len(data)==1440
 wr('mixtures.tsv','pair locus replicate depth target expected median low high informative naive arcas exact inferred_low inferred_high observed',data)
 print('mixtures',len(data),flush=True)
if __name__=='__main__':
 for mode in sys.argv[1:]:globals()[mode]()
