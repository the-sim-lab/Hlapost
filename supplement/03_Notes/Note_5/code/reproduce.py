from study import *
import json
from scipy.stats import rankdata
d=N(5)
rng=np.random.default_rng(20261122)
c=load(d/'input/ccle_folded.tsv')
clusters=[x[['dna_minor_frac','beta_minor']].values for _,x in c.groupby('line_id',sort=False)]
def rho(x):return float(np.corrcoef(rankdata(x[:,0]),rankdata(x[:,1]))[0,1])
R=[rho(np.concatenate([clusters[i] for i in js])) for js in rng.integers(0,len(clusters),size=(2000,len(clusters)))]
def boot(x,col):
    g=x.groupby('pair',sort=False)[col].agg(['size','sum'])
    assert len(g)==30
    s,n=g['sum'].values,g['size'].values
    ids=rng.integers(0,len(g),size=(2000,len(g)))
    return [s.sum()/n.sum(),*np.percentile(s[ids].sum(axis=1)/n[ids].sum(axis=1),[2.5,97.5])]
mix['mae_delta']=(mix['median']-mix.expected).abs()-(mix.arcas-mix.expected).abs()
mix['depleted']=mix.high<.2
out={'ccle':[rho(np.concatenate(clusters)),*np.percentile(R,[2.5,97.5])]}
for label,subset,col in [('mae',mix.dropna(subset=['mae_delta']),'mae_delta'),('boundary',mix[mix.target==.2],'depleted')]:
    out[label]={str(k):boot(x,col) for k,x in subset.groupby('depth',sort=False)}
ref=json.loads((d/'results/bootstrap.json').read_text())
for name in ['mae','boundary']:
    for k,v in out[name].items():assert np.allclose(ref[name][k],v,atol=1e-10),(name,k,v,ref[name][k])
assert np.allclose(ref['ccle'],out['ccle'])
save('03_Notes/Note_5/bootstrap.tsv','metric depth estimate lower upper',[[name,k,*v] for name in ('mae','boundary') for k,v in out[name].items()]+[['ccle','all',*out['ccle']]])
a=load(d/'input/ccle_loci.tsv')
a['status']=np.where(a.dna_minor==0,'lost',np.where(a.dna_minor_frac==.5,'balanced','imbalanced'))
z=a.groupby('status').het.agg(['size','sum'])
assert len(a)==279 and z.loc['lost','sum']==6 and (z.loc[['balanced','imbalanced'],'sum']==89).all()
save('03_Notes/Note_5/ccle_zygosity.tsv','DNA_group loci RNA_heterozygous',z.reset_index().values)
summary=[]
for dna,group in c.groupby('dna_minor_frac'):
    q1,med,q3=np.quantile(group.beta_minor,[.25,.5,.75])
    summary.append([dna,len(group),med,q1,q3])
ref=pd.read_csv(d/'results/ccle/ccle_beta_vs_dna.csv')
assert np.allclose(ref.iloc[:,1:].values,summary,atol=.000501)
save('03_Notes/Note_5/ccle_folded_summary.tsv','dna_minor_fraction n_loci median q1 q3',summary)
