from study import *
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

z=scores.rename(columns={'cohort':'dataset','matches':'score'}).copy()
z['sample']=z.dataset+'_'+z.donor
z['exact']=(z.score==2).astype(int)
def summary(group):
    x=z.groupby(group).agg(donors=('sample','nunique'),evaluated=('score','size'),called=('called','sum'),matches=('score','sum'),exact=('exact','sum')).reset_index()
    x['call_pct']=100*x.called/x.evaluated
    x['allele_acc_called']=50*x.matches/x.called
    x['genotype_acc_called']=100*x.exact/x.called
    x['allele_acc_all']=50*x.matches/x.evaluated
    return x
def check_csv(x,i,name):
    ref=pd.read_csv(F(i)/'results'/(name+'.csv'))
    pd.testing.assert_frame_equal(x.reset_index(drop=True),ref,check_dtype=False,check_exact=False,rtol=1e-9,atol=1e-10)
    x.to_csv(OUT/'02_Figures'/('Figure_S'+str(i))/(name+'.csv'),index=False,float_format='%.17g')
    print('  '+name+': '+str(len(x))+' rows verified')
def finish_at(dest):
    def finish(fig,name):
        fig.savefig(dest/(name+'.pdf'),bbox_inches='tight',pad_inches=.06,metadata={'CreationDate':None})
        fig.savefig(dest/(name+'.png'),bbox_inches='tight',pad_inches=.06,dpi=170)
        plt.close(fig)
    return finish
