from plots import *
from matplotlib.backends.backend_pdf import PdfPages
d=pd.read_csv('tables/thresholds.csv');n=pd.read_csv('tables/native.csv')
with PdfPages('figures/All_depths.pdf') as pdf:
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
