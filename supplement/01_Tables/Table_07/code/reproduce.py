from study import *
rows=[]
for pr in ['Bulk','3prime','5prime']:
    for d in (0,100 if pr=='Bulk' else 10):
        x=runs[(runs.protocol==pr)&(runs.depth==d)]
        label=('100 read pairs' if d else 'Full depth') if pr=='Bulk' else ('10 cells' if d else 'All cells')
        rows.append(['Bulk' if pr=='Bulk' else '10x '+pr[0]+'′',label,*[f'{(y.exit==0).sum()}/{len(y)}' for y in [x[x.tool==t] for t in tools]]])
table(7,'protocol input HLApost OptiType arcasHLA',rows)
