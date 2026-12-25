from study import *
names=dict(hlapost='HLApost',optitype='OptiType',arcashla='arcasHLA',t1k='T1K',seq2hla='seq2HLA',hisatgenotype='HISAT-genotype',hlavbseq='HLA-VBSeq',bwakit='bwakit',hlapers='HLApers',hlaminer='HLAminer',hlaforest='HLAforest',rna2hla='RNA2HLA',hlaprofiler='HLAProfiler')
# Average within each donor before averaging across donors, including partial tool coverage.
means=scores[scores.protocol=='Bulk'].groupby(['cohort','tool','depth','donor']).matches.mean()
rows=[]
for c in ['GEUVADIS','MAGE']:
    for t,label in names.items():
        r=[c,label]
        for d in [0,1000,500,100]:
            try:x=means.loc[c,t,d]
            except KeyError:r.append('—');continue
            r.append(f'{50*np.mean(x.values):.2f} ({len(x)})')
        rows.append(r)
table(1,'cohort tool full pairs_1000 pairs_500 pairs_100',rows)
