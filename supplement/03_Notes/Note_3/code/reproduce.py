from study import *
e=load(T(5)/'input/eligibility.tsv')
x=scores[(scores.tool=='hlapost')&(scores.protocol!='Bulk')]
rows=[]
for c,g in e.groupby('cohort'):
    z=x[x.cohort==c]
    counts=[]
    for n in celldepths:
        eligible=set(g.loc[g.hla_positive>n,'donor'])
        assert eligible==set(z.loc[z.depth==n,'donor'])
        counts.append(len(eligible))
    rows.append([c,g.provided.sum(),g.hla_positive.sum(),*counts])
save('03_Notes/Note_3/cell_retention.tsv','cohort provided retained all c200 c100 c50 c20 c10',rows)
u=load(N(3)/'results/utr-extraction.tsv')
x=u.pivot(index='library',columns='reference',values='extracted_read_count')
assert len(x)==2 and x.columns[0]=='CDS'
save('03_Notes/Note_3/utr_comparison.tsv','library CDS CDS_plus_UTR fold_change',[[name,a,b,b/a] for name,(a,b) in x.iterrows()])
