from metrics import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
plt.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'axes.labelcolor':'#17283d','axes.edgecolor':'#718090','xtick.color':'#263849','ytick.color':'#263849','axes.titlelocation':'left','axes.titleweight':'bold'})
co=['GSE120221','GSE205796','GSE324622','Minervina','GEUVADIS','MAGE']
labels=['3′   GSE120221','3′   GSE205796','3′   GSE324622','5′   PRJNA744851','Bulk   GEUVADIS','Bulk   MAGE']
colors=['#067e89']*3+['#bd5328']+['#535b96']*2
names=dict(hlapost='HLApost',optitype='OptiType',arcashla='arcasHLA',t1k='T1K',seq2hla='seq2HLA',hisatgenotype='HISAT-genotype',hlavbseq='HLA-VBSeq',bwakit='bwakit',hlapers='HLApers',hlaminer='HLAminer',hlaforest='HLAforest',rna2hla='RNA2HLA',hlaprofiler='HLAProfiler')
palette=dict(hlapost='#00746f',optitype='#b34616',arcashla='#6251a4')
def finish(fig,name):
 fig.savefig('figures/'+name+'.pdf',bbox_inches='tight',pad_inches=.06)
 fig.savefig('figures/'+name+'.png',bbox_inches='tight',pad_inches=.06,dpi=170)
 plt.close(fig)
def coverage():
 d=pd.concat([load('raw/'+c+'.coverage.tsv') for c in co],ignore_index=True).fillna(0)
 assert d[d.locus=='ALL'].groupby('dataset').size().reindex(co).tolist()==[19,48,268,19,267,196]
 assert d[d.locus=='ALL'].input.sum()==2661151
 d['pct23']=100*d.hit23/d.mapped;d['pct20bp']=100*d.hit20/d.mapped;d['pct_input']=100*d.hit23/d.input.replace(0,np.nan)
 d['pct_cds']=100*d.hit23/d.cds
 for j in range(1,9):d['norm'+str(j)]=1000*d['depth_E'+str(j)]/d.mapped
 d['pct2']=100*d.overlap_E2/d.mapped;d['pct3']=100*d.overlap_E3/d.mapped
 save(d,'exon_by_sample')
 s=d.groupby(['dataset','locus']).agg(n=('sample','size'),mapped=('mapped','sum'),hits=('hit23','sum'),median=('pct23','median'),q1=('pct23',lambda x:x.quantile(.25)),q3=('pct23',lambda x:x.quantile(.75)),exon2=('pct2','median'),exon3=('pct3','median'),overlap20=('pct20bp','median'),all_input=('pct_input','median'),cds_only=('pct_cds','median')).reset_index()
 save(s,'exon_summary')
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
 fig,ax=plt.subplots(figsize=(2.22,1.04));dot(ax,True);ax.text(-.51,1.07,'E',transform=ax.transAxes,weight='bold',fontsize=10);ax.text(-.41,1.07,'HLA class I exon coverage',transform=ax.transAxes,fontsize=8);finish(fig,'Fig2E')
 fig,(a,b)=plt.subplots(2,1,figsize=(6.0,5.2),gridspec_kw={'hspace':.66})
 dot(a);a.set_title('A    Reads overlapping exon 2 or 3',pad=10)
 mat=d[d.locus=='ALL'].groupby('dataset')[['norm'+str(i) for i in range(1,9)]].median().loc[co].values
 b.imshow(np.log1p(mat),aspect='auto',cmap=LinearSegmentedColormap.from_list('sea',['#f4f7f8','#c8e9e6','#62bab4','#005257']))
 for (i,j),v in np.ndenumerate(mat):b.text(j,i,('%.1f'%v if v>=.05 else '<0.1'),ha='center',va='center',color='white' if np.log1p(v)>.78*np.log1p(mat.max()) else '#142537',fontsize=8)
 b.set(xticks=range(8),xticklabels=range(1,9),yticks=range(6),yticklabels=labels,xlabel='Coding exon');b.tick_params(length=0)
 b.set_title('B    Mean depth per 1,000 mapped reads, median across donors',pad=10)
 finish(fig,'Exons')
def native():
 d=pd.read_csv('tables/native_by_cohort.csv');x=pd.read_csv('tables/native.csv')
 fig,axs=plt.subplots(5,3,figsize=(7.1,8.65),sharex=True,sharey=True)
 for ax,(t,nm) in zip(axs.flat,names.items()):
  for ds,col,m in [('GEUVADIS','#006d77','o'),('MAGE','#b74f1d','^')]:
   z=d[(d.tool==t)&(d.dataset==ds)&d.depth.isin([0,1000,500,100])].copy()
   z=z.sort_values('depth',key=lambda x:x.replace(0,99999))
   ax.plot(z.call_pct,z.allele_acc_called,marker=m,c=col,lw=.8,ms=4,alpha=.85)
   for _,r in z[z.called==0].iterrows():ax.scatter(0,-7,marker=m,c=col,s=17)
  ax.set_title(nm,fontsize=10);ax.set(xlim=(-4,105),ylim=(-12,105),xticks=[0,50,100],yticks=[0,50,100]);ax.grid(alpha=.15);ax.tick_params(labelbottom=True,labelsize=7)
 for ax in axs.flat[13:]:ax.axis('off')
 fig.legend([Line2D([],[],c=c,marker=m) for c,m in [('#006d77','o'),('#b74f1d','^')]],co[-2:],loc='lower center',bbox_to_anchor=(.64,.06),frameon=False)
 fig.supylabel('G-group allele accuracy among called loci (%)',fontsize=10);fig.supxlabel('Locus call rate among evaluated records (%)',fontsize=10);fig.tight_layout(pad=1.35);finish(fig,'Bulk_baselines')
 fig,axs=plt.subplots(2,3,figsize=(7.2,4.45),sharey=True)
 for j,(pr,title,ds) in enumerate([('3prime','10x 3′',[10,20,50,100,200,0]),('5prime','10x 5′',[10,20,50,100,200,0]),('Bulk','Bulk',[100,200,500,1000,2000,5000,20000,0])]):
  for t,col in palette.items():
   z=x[(x.protocol==pr)&(x.tool==t)].set_index('depth').loc[ds]
   for i,y in enumerate(['call_pct','allele_acc_called']):
    ax=axs[i,j];ax.plot(range(len(ds)),z[y],color=col,marker=dict(hlapost='o',optitype='s',arcashla='^')[t],ms=4,lw=1.35,label=names[t],alpha=.92)
    ax.set(ylim=(-4,104),xticks=range(len(ds)),xticklabels=[str(n//1000)+'k' if n>=1000 else str(n or 'All') for n in ds]);ax.tick_params(labelsize=7);ax.grid(axis='y',alpha=.18)
  axs[0,j].set_title(title);axs[1,j].set_xlabel('HLA read pairs' if j==2 else 'Cells per donor')
 axs[0,0].set_ylabel('Locus call rate (%)');axs[1,0].set_ylabel('Accuracy among calls (%)')
 fig.legend(*axs[0,0].get_legend_handles_labels(),loc='upper center',ncol=3,frameon=False)
 fig.tight_layout(rect=[0,0,1,.91]);finish(fig,'Default_calls')
def curves():
 d=pd.read_csv('tables/thresholds.csv');n=pd.read_csv('tables/native.csv')
 fig,axs=plt.subplots(3,3,figsize=(7.2,6.9),sharex=True,sharey=True)
 for j,(pr,title,ds) in enumerate([('3prime','3′',[0,50,10]),('5prime','5′',[0,50,10]),('Bulk','Bulk',[0,500,100])]):
  for i,k in enumerate(ds):
   ax=axs[i,j];ax.set_title(title+'   '+(str(k)+(' pairs' if j==2 else ' cells') if k else 'Full input'),fontsize=10)
   for t,col in palette.items():
    z=d[(d.protocol==pr)&(d.tool==t)&(d.depth==k)]
    r=n[(n.protocol==pr)&(n.tool==t)&(n.depth==k)].iloc[0]
    ax.plot(z.call_pct,z.allele_acc_called,c=col,lw=1.15,label=names[t])
    if r.called:ax.scatter(r.call_pct,r.allele_acc_called,s=23,color=col,marker=dict(hlapost='o',optitype='s',arcashla='^')[t],edgecolor='white',linewidth=.35,zorder=4)
    else:ax.text(.04,.06,names[t]+' returned no calls',transform=ax.transAxes,fontsize=7,color=col)
   ax.set(xlim=(-2,104),ylim=(-2,104),xticks=[0,25,50,75,100]);ax.grid(alpha=.17);ax.tick_params(labelsize=8)
 fig.legend(*axs[0,0].get_legend_handles_labels(),loc='upper center',ncol=3,frameon=False)
 fig.supylabel('G-group allele accuracy among retained calls (%)',fontsize=10);fig.supxlabel('Retained locus calls (% of all evaluated loci)',fontsize=10)
 fig.tight_layout(rect=[.015,.015,1,.94]);finish(fig,'Thresholds')
if __name__=='__main__':
 for k in sys.argv[1:]:globals()[k]()
