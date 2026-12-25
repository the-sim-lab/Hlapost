from study import *
b=load(T(4)/'input/bulk_prior.tsv')
rows=[]
for c,g in b.groupby('condition'):
    rows.append([depth(c),g.donor.nunique(),*[f'{v}/{len(g)}' for v in [g.changed.sum(),(g.freq_matches==2).sum(),(g.uniform_matches==2).sum()]]])
table(4,'pairs donors changed frequency uniform',rows)
p=addcols(load(T(4)/'input/sc_prior.tsv'))
rows=[]
for pr in ['3prime','5prime']:
    for d in celldepths:
        g=p[(p.protocol==pr)&(p.depth==d)]
        n=len(g);freq=(g.freq_matches==2).sum();flat=(g.uniform_matches==2).sum()
        rows.append([pr[0]+'′',d or 'All',len(g[['cohort','donor']].drop_duplicates()),n,g.changed.sum(),*[f'{v} ({100*v/n:.2f})' for v in [freq,flat]]])
table(4,'protocol cells donors loci changed frequency uniform',rows,1)
