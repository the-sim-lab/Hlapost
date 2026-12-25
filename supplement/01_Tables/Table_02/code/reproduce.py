from study import *
rows=[]
for d in bulkdepths:
    g=mage[mage.depth==d]
    called=g[g.support>=.99]
    n=len(called)
    errors=(called.matches!=2).sum()
    rows.append([display(d),f'{n:,}/{len(g):,}',errors,f'{100*(n-errors)/n:.2f}%'])
table(2,'pairs retained/total incorrect exact_accuracy',rows)
