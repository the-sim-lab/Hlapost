from study import *
g=runs.copy()
g['dataset']=g.cohort.replace({'GEUVADIS':'GEUVADIS 267','MAGE':'MAGE 196'})
g['level']=[('full' if d==0 else str(d)) if p=='Bulk' else ('all' if d==0 else 'c'+str(d)) for p,d in zip(g.protocol,g.depth)]
g['success']=g.exit.eq(0)
u=g.groupby(['dataset','level','tool']).success.agg(['size','sum']).reset_index()
u.columns=['dataset','depth','tool','attempted','success']
ref=load(T(7)/'results/run-completion.tsv')
assert len(ref)==len(u)==len(u.merge(ref))==120
bad=g[~g.success].groupby(['dataset','level','tool']).size().rename('n').reset_index().rename(columns={'level':'depth'})
reasons=load(N(4)/'results/failure-reasons.tsv').groupby(['dataset','depth','tool']).n.sum().reset_index()
assert len(bad)==len(reasons)==len(bad.merge(reasons))
save('03_Notes/Note_4/completion_all_depths.tsv',list(u),u.values)
