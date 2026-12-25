from study import *
A=[];B=[]
for d,g in mix.groupby('depth'):
    mae=(g['median']-g.expected).abs().mean()
    floor=np.sqrt(2/math.pi*g.expected*(1-g.expected)/g.informative.clip(lower=1)).mean()
    n=((g.low<=g.expected)&(g.expected<=g.high)).sum()
    A.append([display(d),f'{100*mae:.2f}',f'{mae/floor:.2f}',f'{n}/{len(g)} ({100*n/len(g):.1f}%)'])
    B.append([display(d),*[f'{(x.high<.2).sum()}/{len(x)}' for _,x in g.groupby('target')]])
table(10,'pairs MAE_pp MAE_over_reference coverage',A)
table(10,'pairs target_02pct target_05pct target_10pct target_20pct target_35pct target_50pct',B,1)
