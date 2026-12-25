"""Paired donor contrasts, percentile bootstrap and Holm adjustment across eight comparisons."""
from study import *
from scipy.stats import wilcoxon
d=scores[(scores.protocol=='Bulk')&scores.tool.isin(tools[:2])]
rng=np.random.default_rng(20261123)
rows=[];seeds=[]
for n in bulkdepths:
    x=d[d.depth==n]
    a=x.groupby(['cohort','donor','tool']).matches.sum().unstack()
    delta=(a.hlapost-a.optitype).to_numpy()
    assert len(delta)==463
    pp=delta*50/(3 if not n else 6)
    lo,hi=np.percentile(rng.choice(pp,(2000,len(pp)),replace=True).mean(axis=1),[2.5,97.5])
    p=wilcoxon(delta[delta!=0],zero_method='wilcox',alternative='two-sided',mode='approx',correction=False).pvalue
    rows.append([n or 'full',pp.mean(),lo,hi,p])
    if n:
        for condition,z in x[x.tool=='hlapost'].groupby('condition'):
            seeds.append([n,condition[-1],z.matches.sum(),2*len(z),50*z.matches.mean()])
order=np.argsort([r[-1] for r in rows])
adj=np.zeros(len(rows))
adj[order]=np.minimum(1,np.maximum.accumulate([rows[j][-1]*(len(rows)-i) for i,j in enumerate(order)]))
for i,r in enumerate(rows):r.append(adj[i])
for f,v in [('bulk-paired-statistics',rows),('bulk-accuracy-by-seed',seeds)]:
    ref=load(N(1)/'results'/(f+'.tsv'))
    assert np.allclose(ref.iloc[:,1:].to_numpy(float),np.array([r[1:] for r in v],float),rtol=1e-6,atol=1e-8)
    save('03_Notes/Note_1/'+f+'.tsv',list(ref),v)
