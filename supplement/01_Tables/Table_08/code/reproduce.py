from study import *
rows=[]
for ds in ['GEUVADIS','MAGE','GSE120221','GSE205796','GSE324622','Minervina']:
    r=[ds if ds!='Minervina' else 'PRJNA744851']
    for t in tools:
        for d in (0,100 if protocol(ds)=='Bulk' else 10):
            x=runs[(runs.cohort==ds)&(runs.tool==t)&(runs.depth==d)]
            r.append(f'{(x.exit==0).sum()}/{len(x)}')
    rows.append(r)
table(8,'cohort HLApost_full HLApost_reduced OptiType_full OptiType_reduced arcasHLA_full arcasHLA_reduced',rows)
