from plot_helpers import *
dest=OUT/'02_Figures/Figure_S4'
dest.mkdir(parents=True,exist_ok=True)
finish=finish_at(dest)
def native():
 d=summary(['dataset','tool','depth'])
 check_csv(d,4,'native_by_cohort')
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

native()
