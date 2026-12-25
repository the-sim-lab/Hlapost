from study import *
e=load(T(5)/'input/eligibility.tsv').set_index(['cohort','donor'])
fixed=e[e.hla_positive>200].index
excluded=e[e.iloc[:,2:].sum(axis=1)>0].index
a=scores[scores.protocol!='Bulk'].groupby(['cohort','donor','depth','tool']).matches.mean().unstack()/2
assert set(a.xs(200,level='depth').index)==set(fixed)
rng=np.random.default_rng(20261122)
groups=[['Minervina'],['GSE120221'],['GSE205796','GSE324622'],['GSE120221','GSE205796','GSE324622'],list(e.index.get_level_values(0).unique())]
by={}
# Preserve all five archival bootstrap strata and their order.
for j,group in enumerate(groups):
    for d in celldepths:
        v=a.xs(d,level='depth')
        x=v[v.index.get_level_values(0).isin(group)&v.index.isin(fixed)]
        delta=100*(x.hlapost-x.optitype).to_numpy()
        boot=delta[rng.integers(len(delta),size=(2000,len(delta)))].mean(axis=1)
        lo,hi=np.quantile(boot,[.025,.975])
        by[j,d]=['Fixed 10x '+('5′' if j==0 else '3′'),d or 'All',len(x),*[f'{100*x[t].mean():.2f}' for t in tools],f'{delta.mean():+.2f} [{lo:.2f}, {hi:.2f}]']
rows=[by[j,d] for j in [3,0] for d in celldepths]
for d in celldepths:
    v=a.xs(d,level='depth')
    x=v[(v.index.get_level_values(0)!='Minervina')&~v.index.isin(excluded)]
    rows.append(['10x 3′ after exclusions',d or 'All',len(x),*[f'{100*x[t].mean():.2f}' for t in tools],f'{100*(x.hlapost-x.optitype).mean():+.2f}'])
table(6,'analysis cells donors HLApost_pct OptiType_pct arcasHLA_pct difference_pp_95CI',rows)
