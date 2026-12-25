import csv, collections, numpy as np
from scipy.stats import wilcoxon
from pathlib import Path
home=Path(__file__).resolve().parent
a=Path('/data/project/HLA_tool_benchmark_portable_20261108/analysis')
data=collections.defaultdict(lambda:collections.defaultdict(list))
for row in csv.DictReader((a/'scores_long.tsv').open(),delimiter='\t'):
 if row['tool'] in ('hlapost','optitype'):
  count=row['cond'].split('_')[0].lstrip('n')
  data[count,row['tool']][row['set']+'-'+row['sample']].append(int(row['score_g']))
rng=np.random.default_rng(20261123); res=[]
for count in ['full','20000','5000','2000','1000','500','200','100']:
 ha,ot=data[count,'hlapost'],data[count,'optitype']; keys=sorted(ha)
 assert set(keys)==set(ot) and len(keys)==463
 k=3 if count=='full' else 6
 assert all(len(ha[i])==len(ot[i])==k for i in keys)
 delta=np.array([sum(ha[i])-sum(ot[i]) for i in keys])
 d=delta*50/k
 lo,hi=np.percentile(rng.choice(d,(2000,len(d)),replace=True).mean(axis=1),[2.5,97.5])
 p=wilcoxon(delta[delta!=0],zero_method='wilcox',alternative='two-sided',mode='approx',correction=False).pvalue
 res.append([count,d.mean(),lo,hi,p])
ix=np.argsort([r[4] for r in res]); adj=np.zeros(len(res))
adj[ix]=np.minimum(1,np.maximum.accumulate([res[j][4]*(len(ix)-i) for i,j in enumerate(ix)]))
with (home/'paired.tsv').open('w') as f:
 for i,row in enumerate(res): print(*row,adj[i],sep='\t',file=f)
