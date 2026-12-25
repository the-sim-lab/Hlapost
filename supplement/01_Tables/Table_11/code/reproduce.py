from study import *
rows=[];full=[]
for (d,t),x in mix.groupby(['depth','target']):
    exact=(x.exact==1)
    joint=exact & (x.inferred_low<=x.expected)&(x.expected<=x.inferred_high)
    expected=(x.low<=x.expected)&(x.expected<=x.high)
    obs=(x.low<=x.observed)&(x.observed<=x.high)
    vals=[exact.sum(),joint.sum(),expected.sum()]
    assert x.observed.notna().sum() in [0,len(x)]
    full.append([d,t,len(x),*vals,obs.sum() if x.observed.notna().all() else ''])
    if d==20000 or t==.02:
        rows.append([display(d),f'{100*t:.0f}%',*[f'{n}/{len(x)}' for n in vals],f'{obs.sum()}/{len(x)}' if x.observed.notna().all() else '—'])
table(11,'pairs target exact exact_and_covered covered_expected covered_observed',rows)
ref=load(T(11)/'results/mixture-genotypes-and-coverage.tsv')
assert np.allclose(np.asarray([[v if v!='' else np.nan for v in r] for r in full]),ref.to_numpy(),equal_nan=True)
