from study import *
import json
p=N(6)/'input'
a,b=[json.loads((p/(f+'.json')).read_text()) for f in ['conditional_tumor_cell','conditional_tumor_sample_immune']]
umi=load(p/'per_allele_expression.tsv').groupby(['group','locus']).umi.sum()
rows=[]
for l in 'ABC':
    x,y=a[l]['beta'],b[l]['beta']
    m=np.outer(x['posterior_mass'],y['posterior_mass']).ravel()
    raw=100*umi['tumour cells',l]/umi['tumour-infiltrating immune',l]
    for second in [0,1]:
        u,v=[abs(second-np.array(g['posterior_grid'])) for g in [x,y]]
        ratio=(raw*u[:,None]/v[None,:]).ravel()
        order=np.argsort(ratio)
        q=ratio[order][np.searchsorted(np.cumsum(m[order]),[.025,.5,.975])]
        pt=raw*abs(second-x['beta_median'])/abs(second-y['beta_median'])
        rows.append([x['allele_b' if second else 'allele_a'],pt,*q])
ref=load(N(6)/'results/case-conditional-abundance.tsv')
assert ref.allele.tolist()==[r[0] for r in rows]
assert np.allclose(ref.iloc[:,1:].values,np.array([r[1:] for r in rows]),rtol=0,atol=5.01e-6)
save('03_Notes/Note_6/conditional_abundance.tsv',list(ref),rows)
x=load(N(6)/'results/tumour_subsampling.tsv')
assert len(x)==60 and not x.duplicated(['tumour_cells','replicate','locus']).any()
assert (x.hlapost_ci95_high<.20).all() and (x.hlapost_ci95_low<=x.hlapost_fraction).all() and (x.hlapost_fraction<=x.hlapost_ci95_high).all()
r=x.assign(depleted=x.hlapost_ci95_high<.2).groupby(['tumour_cells','locus']).depleted.agg(['sum','size'])
save('03_Notes/Note_6/depletion.tsv','cells locus depleted tested',r.reset_index().values)
from scipy.stats import binomtest
sites=load(p/'site_counts_masked.tsv')
for label in ['blood','infiltrate','tumor']:
    sites=sites[(sites[label+'_1']+sites[label+'_2'])>=10]
rows=[]
for l,x in sites.groupby('locus'):
    n=len(x)
    lower=(x.tumor_1*x.blood_2 < x.blood_1*x.tumor_2).sum()
    rows.append(['HLA-'+l,lower,n,binomtest(int(lower),n).pvalue])
ref=load(N(6)/'results/site_direction_counts.tsv')
assert np.allclose(ref.iloc[:,1:],np.array([v[1:] for v in rows]),rtol=1e-7,atol=1e-15)
save('03_Notes/Note_6/site_direction_counts.tsv',list(ref),rows)
sites=load(p/'chr6_counts_masked.tsv')
rows=[]
for reg,x in sites.groupby('region'):
    frac=x.tumor_alt_count/(x.tumor_alt_count+x.tumor_ref_count)
    rows.append([reg,len(x),((frac<=.1)|(frac>=.9)).sum()])
ref=load(N(6)/'results/chr6_summary.tsv')
assert ref.values.tolist()==rows
save('03_Notes/Note_6/chr6_summary.tsv',list(ref),rows)
