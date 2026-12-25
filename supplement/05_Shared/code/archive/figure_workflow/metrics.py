from common import *
import pandas as pd,numpy as np
def load(p):return pd.read_csv(p,sep='\t',keep_default_na=False)
def save(d,name):d.to_csv('tables/'+name+'.csv',index=False,float_format='%.17g')
def proto(ds):return 'Bulk' if ds in ('MAGE','GEUVADIS') else ('5prime' if ds=='Minervina' else '3prime')
def depth(c):return 0 if c in ['all_umi','full'] else int(c.split('_')[0][1:])
key=['dataset','sample','condition','locus']
def main(final):
 records=[]
 for ds,r in sc():records.append([ds,r['sample'],r['condition'],r['locus'],r['tool'],r['call'],int(r['score_g']),None])
 for f in (A/'existing_predictions').glob('*predictions_all.tsv'):
  ds='MAGE' if f.name.startswith('mage') else 'GEUVADIS'
  for r in rows(f):
   assert (r['nocall']=='True')==(r['call']=='NO_CALL'),r
   records.append([ds,r['sample'],r['cond'],r['locus'],r['tool'],r['call'],int(r['score']),r['posterior'] or None])
 for r in rows(A/'scores_long.tsv'):
  if r['tool'] in ['hlapost','arcashla','optitype']:continue
  records.append(['MAGE' if r['set'].startswith('mage') else 'GEUVADIS',r['sample'],r['cond'],r['locus'],r['tool'],r['call'],int(r['score_g']),None])
 d=pd.DataFrame(records,columns=key+['tool','call','score','posterior'])
 assert not d.duplicated(key+['tool']).any()
 d['protocol']=d.dataset.map(proto);d['depth']=d.condition.map(depth)
 d['called']=(d.call!='NO_CALL').astype(int);d['exact']=(d.score==2).astype(int)
 assert not d.loc[d.called==0,'score'].any()
 def summary(group):
  x=d.groupby(group).agg(donors=('sample','nunique'),evaluated=('score','size'),called=('called','sum'),matches=('score','sum'),exact=('exact','sum')).reset_index()
  x['call_pct']=100*x.called/x.evaluated;x['allele_acc_called']=50*x.matches/x.called;x['genotype_acc_called']=100*x.exact/x.called;x['allele_acc_all']=50*x.matches/x.evaluated
  return x
 save(summary(['dataset','tool','depth']),'native_by_cohort')
 x=summary(['protocol','tool','depth']);save(x,'native')
 print(x[(x.tool.isin(['hlapost','arcashla','optitype'])) & x.depth.isin([0,10,100])].round(2).to_string(index=False))
 if final:
  p=load('raw/fixed.tsv');assert p.abs_diff.max()<1e-7 and len(p)==9126 and p.reproduced.eq(1).all() and not p.duplicated(key).any()
  p['protocol']=p.dataset.map(proto);p['depth']=p.condition.map(depth)
  p['changed']=p.freq!=p.flat;p['gain']=(p.score==2)&(p.score_flat!=2);p['loss']=(p.score!=2)&(p.score_flat==2)
  p['correct']=p.score==2;p['correct_flat']=p.score_flat==2
  p['called']=p.freq!='NO_CALL';p['called_flat']=p.flat!='NO_CALL'
  for group,name in [('protocol','prior'),('dataset','prior_by_cohort')]:
   x=p.groupby([group,'depth']).agg(donors=('sample','nunique'),loci=('score','size'),changed=('changed','sum'),freq=('correct','sum'),flat=('correct_flat','sum'),gain=('gain','sum'),loss=('loss','sum'),freq_called=('called','sum'),flat_called=('called_flat','sum'),freq_allele=('score','mean'),flat_allele=('score_flat','mean')).reset_index()
   for c in ['freq','flat']:x[c+'_pct']=100*x[c]/x.loci;x[c+'_allele']*=50
   save(x,name)
 p=load('raw/archive.tsv')
 assert len(p)==9126
 s=load('raw/support.tsv');assert len(s)==9987
 s=s.melt(id_vars=key[:3]+['objective'],var_name='locus',value_name='support')
 d=d[d.tool.isin(['hlapost','arcashla','optitype'])].merge(s,on=key,how='left',validate='many_to_one').merge(p[key+['original_posterior']].rename(columns={'original_posterior':'scpost'}),on=key,how='left',validate='many_to_one')
 d['rank']=pd.to_numeric(np.select([d.tool=='optitype',d.tool=='arcashla'],[d.objective,d.support],default=d.posterior.fillna(d.scpost)),errors='coerce')
 missing=d[(d.called==1)&d['rank'].isna()];save(missing,'missing_support');print('missing',len(missing))
 curves=[]
 for (pr,t,n),g in d.groupby(['protocol','tool','depth']):
  z=g[g.called==1].groupby('rank')[['score','exact','called']].sum().sort_index(ascending=False).cumsum().reset_index()
  z['protocol']=pr;z['tool']=t;z['depth']=n;z['evaluated']=len(g);z['call_pct']=100*z.called/len(g);z['allele_acc_called']=50*z.score/z.called;z['genotype_acc_called']=100*z.exact/z.called
  curves.append(z)
 z=pd.concat(curves)
 save(z,'thresholds')
 end=z.groupby(['protocol','tool','depth']).tail(1)
 check=end.merge(pd.read_csv('tables/native.csv'),on=['protocol','tool','depth'],suffixes=('_curve','_native'))
 assert len(missing)==6 and set(missing['sample'])=={'MAGE_HG01461','MAGE_NA19773'} and set(missing.tool)=={'optitype'} and set(missing.depth)=={0}
 clean=check[check.called_curve==check.called_native]
 assert len(clean)==len(check)-1 and np.allclose(clean.allele_acc_called_curve,clean.allele_acc_called_native)
 assert (check.called_native-check.called_curve).sum()==6
 save(check,'curve_endpoints')
if __name__=='__main__':main('final' in sys.argv)
