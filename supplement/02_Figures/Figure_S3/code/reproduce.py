from plot_helpers import *
dest=OUT/'02_Figures/Figure_S3'
dest.mkdir(parents=True,exist_ok=True)
finish=finish_at(dest)
def ranked():
    data=z[z.tool.isin(tools)].copy()
    missing=data[(data.called==1)&data.support.isna()]
    assert len(missing)==6 and missing.dataset.eq('MAGE').all() and missing.tool.eq('optitype').all()
    missing[['dataset','donor','condition','locus','tool']].to_csv(dest/'missing_support.csv',index=False)
    curves=[]
    for (pr,t,n),g in data.groupby(['protocol','tool','depth']):
        x=g[g.called==1].groupby('support')[['score','exact','called']].sum().sort_index(ascending=False).cumsum().reset_index().rename(columns={'support':'rank'})
        x['protocol']=pr
        x['tool']=t
        x['depth']=n
        x['evaluated']=len(g)
        x['call_pct']=100*x.called/len(g)
        x['allele_acc_called']=50*x.score/x.called
        x['genotype_acc_called']=100*x.exact/x.called
        curves.append(x)
    return pd.concat(curves,ignore_index=True),summary(['protocol','tool','depth'])
data,defaults=ranked()
check_csv(data,3,'thresholds')
ends=data.groupby(['protocol','tool','depth']).tail(1)
comp=ends.merge(defaults,on=['protocol','tool','depth'],suffixes=('_curve','_native'))
check_csv(comp,3,'curve_endpoints')
def curves():
 d,n=ranked()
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

curves()

from matplotlib.backends.backend_pdf import PdfPages
d,n=ranked()
with PdfPages(str(dest/'All_depths.pdf')) as pdf:
 for pr,title,ds in [('3prime','10x 3′',[0,200,100,50,20,10]),('5prime','10x 5′',[0,200,100,50,20,10]),('Bulk','Bulk',[0,20000,5000,2000,1000,500,200,100])]:
  fig,axs=plt.subplots(len(ds)//2,2,figsize=(7.5,9.4),sharex=True,sharey=True)
  for ax,k in zip(axs.flat,ds):
   ax.set_title(title+'   '+(str(k)+(' read pairs' if pr=='Bulk' else ' cells') if k else 'Full input'))
   for t,col in palette.items():
    z=d[(d.protocol==pr)&(d.tool==t)&(d.depth==k)]
    r=n[(n.protocol==pr)&(n.tool==t)&(n.depth==k)].iloc[0]
    ax.plot(z.call_pct,z.allele_acc_called,c=col,lw=1.3,label=names[t])
    if r.called:ax.scatter(r.call_pct,r.allele_acc_called,s=26,color=col,marker=dict(hlapost='o',optitype='s',arcashla='^')[t],edgecolor='white',linewidth=.4,zorder=4)
    else:ax.text(.04,.06,names[t]+' returned no calls',transform=ax.transAxes,color=col)
   ax.set(xlim=(-2,104),ylim=(-2,104));ax.grid(alpha=.18);ax.tick_params(labelbottom=True)
  fig.legend(*axs.flat[0].get_legend_handles_labels(),loc='upper center',ncol=3,frameon=False)
  fig.supylabel('G-group allele accuracy among retained calls (%)');fig.supxlabel('Retained locus calls (% of all evaluated loci)',y=.061)
  fig.text(.5,.018,'Ranked by HLApost posterior, OptiType objective or arcasHLA locus read count. Symbols show default calls.\nTwo full-depth bulk samples lack OptiType scores and contribute only to the default point and denominator.',ha='center',fontsize=8)
  fig.tight_layout(rect=[.015,.087,1,.96]);pdf.savefig(fig);plt.close(fig)

