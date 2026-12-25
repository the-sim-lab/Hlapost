from plot_helpers import *
dest=OUT/'02_Figures/Figure_S1'
dest.mkdir(parents=True,exist_ok=True)
finish=finish_at(dest)
def coverage():
 d=pd.concat([pd.read_csv(F(1)/'input'/(c+'.coverage.tsv'),sep='\t',keep_default_na=False) for c in co],ignore_index=True).fillna(0)
 assert d[d.locus=='ALL'].groupby('dataset').size().reindex(co).tolist()==[19,48,268,19,267,196]
 assert d[d.locus=='ALL'].input.sum()==2661151
 d['pct23']=100*d.hit23/d.mapped;d['pct20bp']=100*d.hit20/d.mapped;d['pct_input']=100*d.hit23/d.input.replace(0,np.nan)
 d['pct_cds']=100*d.hit23/d.cds
 for j in range(1,9):d['norm'+str(j)]=1000*d['depth_E'+str(j)]/d.mapped
 d['pct2']=100*d.overlap_E2/d.mapped;d['pct3']=100*d.overlap_E3/d.mapped
 d.to_csv(dest/'exon_by_sample.csv',index=False,float_format='%.17g')
 s=d.groupby(['dataset','locus']).agg(n=('sample','size'),mapped=('mapped','sum'),hits=('hit23','sum'),median=('pct23','median'),q1=('pct23',lambda x:x.quantile(.25)),q3=('pct23',lambda x:x.quantile(.75)),exon2=('pct2','median'),exon3=('pct3','median'),overlap20=('pct20bp','median'),all_input=('pct_input','median'),cds_only=('pct_cds','median')).reset_index()
 check_csv(s,1,'exon_summary')
 q=s[s.locus=='ALL'].set_index('dataset').loc[co];print(q.round(2).to_string())
 def dot(ax,small=False):
  for i,c in enumerate(co):
   r=q.loc[c]
   if not small:
    y=d[(d.dataset==c)&(d.locus=='ALL')].pct23
    ax.scatter(y,i+np.random.default_rng(1).uniform(-.19,.19,len(y)),s=7,alpha=.22,color=colors[i],edgecolors='none')
   ax.plot([r.q1,r.q3],[i,i],lw=2.1,c=colors[i])
   ax.plot(r['median'],i,'o',color=colors[i],ms=4 if small else 5)
   ax.text(103,i,'%.1f'%r['median'],va='center',fontsize=7 if small else 9)
  ax.set(yticks=range(6),yticklabels=labels,xticks=[0,25,50,75,100],xlim=(-1,101),ylim=(5.5,-.5))
  ax.tick_params(axis='y',length=0);ax.spines['left'].set_visible(False);ax.grid(axis='x',alpha=.18);ax.set_axisbelow(True)
  ax.set_xlabel('Reads overlapping exon 2 or 3 (%)',fontsize=7 if small else 9)
  if small:ax.tick_params(labelsize=7)
 fig,(a,b)=plt.subplots(2,1,figsize=(6.0,5.2),gridspec_kw={'hspace':.66})
 dot(a);a.set_title('A    Reads overlapping exon 2 or 3',pad=10)
 mat=d[d.locus=='ALL'].groupby('dataset')[['norm'+str(i) for i in range(1,9)]].median().loc[co].values
 b.imshow(np.log1p(mat),aspect='auto',cmap=LinearSegmentedColormap.from_list('sea',['#f4f7f8','#c8e9e6','#62bab4','#005257']))
 for (i,j),v in np.ndenumerate(mat):b.text(j,i,('%.1f'%v if v>=.05 else '<0.1'),ha='center',va='center',color='white' if np.log1p(v)>.78*np.log1p(mat.max()) else '#142537',fontsize=8)
 b.set(xticks=range(8),xticklabels=range(1,9),yticks=range(6),yticklabels=labels,xlabel='Coding exon');b.tick_params(length=0)
 b.set_title('B    Mean depth per 1,000 mapped reads, median across donors',pad=10)
 finish(fig,'Exons')
coverage()
