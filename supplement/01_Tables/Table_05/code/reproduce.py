from study import *
a=load(T(5)/'input/eligibility.tsv')
cols=['GEUVADIS','MAGE','bulk_dev','test_C','sc_dev']
rows=[[ds,*a[a.cohort==ds][cols].sum().tolist()] for ds in ('GSE205796','GSE324622')]
table(5,['cohort']+cols,rows)
