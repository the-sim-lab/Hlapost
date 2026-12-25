"""Refresh the bulk timing summaries from the final donor runs and retain the single-cell summaries."""
from pathlib import Path
from zipfile import ZipFile
import pandas as pd

ROOT = Path(__file__).resolve().parent
WORK = ROOT.parent
OUT = ROOT/'table-evidence'
OUT.mkdir(exist_ok=True)
AUDIT = WORK/'audit_sc'
INPUT = Path('/data/project/HLA_tool_benchmark_portable_20261108/analysis/existing_predictions')
labels={'geuvadis267':'GEUVADIS 267','mage196':'MAGE 196'}
parts=[]
for name,label in labels.items():
    sample=pd.read_csv(INPUT/f'{name}_predictions_all.tsv',sep='\t',dtype={'level':str})
    sample=sample.loc[sample.locus.eq('A')].copy()
    sample['dataset']=label
    sample['depth']=sample.level.where(sample.cond.ne('full'),'full')
    assert not sample.duplicated(['sample','cond','tool']).any()
    parts.append(sample)
raw=pd.concat(parts,ignore_index=True)
raw['success']=raw.exit.eq(0)
assert raw.success.all() and raw.wall_s.gt(0).all()
index=['dataset','depth','tool']
counts=raw.groupby(index).agg(attempted=('exit','size'),success=('success','sum')).reset_index()
audited=pd.read_csv(AUDIT/'timing_counts.tsv',sep='\t',dtype={'depth':str})
counts=pd.concat([audited.loc[~audited.dataset.isin(labels.values())],counts]).sort_values(index)
with ZipFile(WORK/'ismb/ninepage-review/HLApost_data_deposit.zip') as archive:
    published=pd.read_csv(archive.open('HLApost_data_deposit_v1/benchmark/runtime_memory.csv')).rename(columns={'ds':'dataset'})
    for filename in ['beta_sim_by_depth_and_beta.csv','beta_sim_table1_by_depth.csv']:
        (OUT/filename).write_bytes(archive.read('HLApost_data_deposit_v1/allelic_fraction/simulation/'+filename))
combined=counts.merge(published,on=index,validate='one_to_one');assert len(combined)==len(counts)==len(published)==120 and (combined.success==combined.n_runs).all()
counts.to_csv(OUT/'run-completion.tsv',sep='\t',index=False)
failures=pd.read_csv(AUDIT/'failed_timing_groups.tsv',sep='\t');failures=failures.loc[~failures.dataset.isin(labels.values())];assert failures.n.sum()==(counts.attempted-counts.success).sum()
failures.to_csv(OUT/'failure-reasons.tsv',sep='\t',index=False)
old=pd.read_csv(AUDIT/'paired_runtime.tsv',sep='\t',dtype={'depth':str})
rows=[]
for group,subset in [('Bulk',raw),*list(raw.groupby('dataset'))]:
    for depth,by_depth in subset.groupby('depth'):
        wide=by_depth.pivot(index=['dataset','sample','cond'],columns='tool',values='wall_s')
        for setting,callers in [('HLApost-OptiType',['hlapost','optitype']),('all three',['hlapost','optitype','arcashla'])]:
            good=wide[callers].dropna(); ratio=good.optitype/good.hlapost; people=ratio.groupby(['dataset','sample']).median(); vals=dict(group=group,depth=depth,success_set=setting,n_runs=len(ratio),n_individuals=len(people))
            for prefix,data in [('individual',people),('run',ratio)]:
                for pct,suffix in [(0.25,'q1'),(0.5,'median'),(0.75,'q3')]:vals[prefix+'_'+suffix]=data.quantile(pct)
            for caller in callers:vals['median_'+caller]=good[caller].median()
            rows.append(vals)
paired=pd.concat([old.loc[~old.group.isin([*labels.values(),'Bulk'])],pd.DataFrame(rows)]).sort_values(['group','depth','success_set'])
assert len(old)==len(paired) and not paired.duplicated(['group','depth','success_set']).any()
full=paired.loc[paired.group.eq('Bulk') & paired.depth.eq('full') & paired.success_set.eq('all three')].iloc[0];assert full.n_runs==full.n_individuals==463 and round(full.individual_median,2)==3.95
paired.to_csv(OUT/'paired-timing.tsv',sep='\t',index=False,float_format='%.5f')
print('Checked 120 completion totals against the archived cohort summaries. Full-depth bulk median ratio:', full.individual_median)

import json
sim=json.loads((WORK/'audit_sim/archive_audit.json').read_text())['by_depth_beta']
check=json.loads((WORK/'audit_sim/realized_extreme.json').read_text()); assert len(check)==60
realized=sum(r['low'] <= r['observed'] <= r['high'] for r in check)
assert realized==26 and sum(r['low']<=r['expected']<=r['high'] for r in check)==19
with (OUT/'mixture-genotypes-and-coverage.tsv').open('w') as f:
    f.write('HLA_read_pairs\ttarget_fraction\tmixtures\texact_two_field_genotypes\texact_and_expected_covered\texpected_covered_given_genotype\tobserved_covered_given_genotype\n')
    for key,r in sim.items():
        depth,target=key.split(':');obs=realized if int(depth)==20000 and float(target)==.02 else ''
        f.write('\t'.join(map(str,[depth,target,r['total'],r.get('exact',0),r.get('exact_with_beta_cover',0),r['given_cover'],obs]))+'\n')
