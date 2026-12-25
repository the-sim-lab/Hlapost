from study import *
edges=[0,.5,.7,.9,.95,.99,1.00001]
rows=[]
for d in bulkdepths:
    g=mage[mage.depth==d]
    bins=[g[(lo<=g.support)&(g.support<hi)] for lo,hi in zip(edges,edges[1:])]
    assert sum(map(len,bins))==len(g)
    rows.extend([[display(d),'Calls',*[len(x) for x in bins]],
                 ['','Mean posterior',*[f'{x.support.mean():.3f}' if len(x) else '—' for x in bins]],
                 ['','Observed accuracy',*[f'{(x.matches==2).mean():.3f}' if len(x) else '—' for x in bins]]])
table(3,'pairs measure 0-0.5 0.5-0.7 0.7-0.9 0.9-0.95 0.95-0.99 0.99-1',rows)
