from plot_helpers import *
dest=OUT/'02_Figures/Figure_S2'
dest.mkdir(parents=True,exist_ok=True)
finish=finish_at(dest)
def native():
 x=summary(['protocol','tool','depth'])
 check_csv(x,2,'native')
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

native()
