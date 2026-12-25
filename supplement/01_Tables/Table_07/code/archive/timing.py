import csv
from collections import Counter, defaultdict
from pathlib import Path
import re

import numpy as np
import pandas as pd

transfer = Path('/data/archive/HLA/HLA_transfer_20261023/1_code_results_docs')
published = pd.read_csv('/data/archive/HLApost_data_deposit_v1/benchmark/runtime_memory.csv')
directory = Path(__file__).parent
tools = ['hlapost', 'optitype', 'arcashla']
sc = transfer / 'sc_benchmark/results'
cohorts = [
    ('GSE205796','sc_scores_GSE205796.tsv','hlapost_imp'),
    ('GSE120221','gse120221_test/scores.tsv','hlapost_f11'),
    ('GSE324622','gse324622_test/scores.tsv','hlapost_f11'),
    ('Minervina','minervina_test/scores.tsv','hlapost_imp'),
]
portable = Path('/data/project/HLA_tool_benchmark_portable_20261108/analysis/existing_predictions')
bulk = [
    ('GEUVADIS 267',portable / 'geuvadis267_predictions_all.tsv'),
    ('MAGE 196',portable / 'mage196_predictions_all.tsv'),
]
run_status = []
all_attempts = Counter()
failures = []
for dataset, path in bulk:
    df = pd.read_csv(path, sep='\t', keep_default_na=False, dtype=str)
    assert set(df.tool) == set(tools)
    assert (df.groupby(['sample','cond','tool']).size() == 3).all()
    for row in df[df.locus == 'A'].itertuples():
        depth = 'full' if row.cond == 'full' else row.level
        status = row.exit
        assert status
        run_status.append((dataset, row.sample, row.cond, depth, row.tool, status, row.wall_s))
        if status != '0':
            failures.append((dataset,row.sample,row.cond,row.tool,status,''))
pattern = re.compile(r'^(\S+) (\S+) (\S+) exit=(\d+) wall=(\S*)')
sc_log_for = {}
for dataset, path, hlapost in cohorts:
    with (sc / path).open() as handle:
        expected = {(r['sample'],r['condition'],r['tool']) for r in csv.DictReader(handle,delimiter='\t')
                    if r['tool'] in {hlapost, 'optitype', 'arcashla'} and (dataset != 'GSE120221' or r['individual'] != 'Q')}
    for sample in sorted({s for (s, _, _) in expected}):
        latest = {}
        for line in (sc / sample / 'task_status.txt').read_text().splitlines():
            found = pattern.match(line)
            if not found:
                continue
            s, condition, tool, status, wall = found.groups()
            if (s, condition, tool) not in expected:
                continue
            latest[s, condition, tool] = (status, wall)
            all_attempts[dataset, condition.split('_')[0], tool.replace(hlapost, 'hlapost'), status] += 1
        for _, condition, archived_tool in sorted(key for key in expected if key[0] == sample):
            status, wall = latest.get((sample, condition, archived_tool), ('unknown',''))
            tool = archived_tool.replace(hlapost, 'hlapost')
            if status == '0':
                float(wall)
            else:
                log = sc / sample / 'runs' / condition / archived_tool / 'run.log'
                failures.append((dataset,sample,condition,tool,status,str(log)))
            run_status.append((dataset,sample,condition,condition.split('_')[0],tool,status,wall))
            sc_log_for[dataset,sample,condition,tool] = (sc / sample / 'runs' / condition / archived_tool / 'time.txt')
table = pd.DataFrame(run_status,columns=['dataset','sample','condition','depth','tool','exit','wall'])
assert not table.duplicated(['dataset','sample','condition','tool']).any()
table['success'] = table.exit == '0'
table['wall'] = pd.to_numeric(table.wall, errors='coerce')
counts = table.groupby(['dataset','depth','tool']).agg(attempted=('exit','count'),success=('success','sum'))
success = table[table.success].copy()
assert success.wall.notna().all()
check = success.groupby(['dataset','depth','tool']).wall.agg(['size','median'])
published = published.rename(columns={'ds':'dataset'}).set_index(['dataset','depth','tool'])
check = check.join(published[['n_runs','wall_median_s']])
bad = check[(check['size'] != check['n_runs']) | (~np.isclose(check['median'],check['wall_median_s'],atol=1e-12))]
print('Published timing summary exact matches:',len(check)-len(bad),'/',len(check),flush=True)
print(bad.to_string(),flush=True)
if len(bad):
    # /usr/bin/time is the final archive record used by the published timing aggregation.
    keys = pd.MultiIndex.from_frame(table[['dataset','depth','tool']])
    for index, row in table.loc[keys.isin(bad.index)].iterrows():
        archive = sc_log_for.get(tuple(row[['dataset','sample','condition','tool']]))
        if archive and archive.exists():
            lines = archive.read_text().strip().splitlines()
            replacement_exit = lines[0].rsplit(' ',1)[-1] if lines[0].startswith('Command exited with non-zero status ') else '0'
            if lines[0].startswith('Command terminated by signal '):
                replacement_exit = str(128+int(lines[0].rsplit(' ',1)[-1]))
            table.loc[index,['exit','success','wall']] = replacement_exit,replacement_exit == '0',float(lines[-1].split()[0])
    success = table[table.success].copy()
    check = success.groupby(['dataset','depth','tool']).wall.agg(['size','median'])
    check = check.join(published[['n_runs','wall_median_s']])
    bad = check[(check['size'] != check['n_runs']) | (~np.isclose(check['median'],check['wall_median_s'],atol=1e-12))]
    print('With direct time.txt verification, summary exact matches:',len(check)-len(bad),'/',len(check),flush=True)
    print(bad.to_string(),flush=True)

def reason(path):
    if not path or not Path(path).exists():
        return 'No corresponding archived run.log'
    data = Path(path).read_text(errors='replace')
    if 'Length mismatch: Expected axis has 0 elements' in data:
        return 'OptiType: length mismatch in empty alignment table'
    if re.search('Out of memory|oom.kill|out-of-memory',data,re.I):
        return 'Out of memory'
    if re.search('Fatal Python|MemoryError|Killed|Command terminated',data,re.I):
        return 'Killed or allocation error'
    matched = re.findall(r'^.*(?:Error:|ERROR|Error |Exception|No HLA|No reads|failed|not supported).{0,225}$',data,re.M|re.I)
    return (matched[-1].strip() if matched else data.strip().splitlines()[-1] if data.strip() else 'Empty log')[:200]

failure_paths = {(d,s,c,t):p for d,s,c,t,st,p in failures}
failure_groups = Counter()
for row in table.loc[~table.success].itertuples():
    path = failure_paths.get((row.dataset,row.sample,row.condition,row.tool),'')
    failure_groups[(row.dataset,row.depth,row.tool,row.exit,reason(path))] += 1
failure_table = pd.DataFrame([(*k,v) for k,v in sorted(failure_groups.items())],columns=['dataset','depth','tool','exit','reason','n'])
failure_table.to_csv(directory / 'failed_timing_groups.tsv',sep='\t',index=False)
print('Failure totals by cohort/condition/tool:')
print(failure_table.to_string(index=False,max_rows=45))
counts = table.groupby(['dataset','depth','tool']).agg(attempted=('exit','count'),success=('success','sum'))
counts.to_csv(directory / 'timing_counts.tsv',sep='\t')
attempt_history = pd.DataFrame([(*key,n) for key,n in all_attempts.items()],columns=['dataset','depth','tool','exit','recorded'])
attempt_history.to_csv(directory / 'sc_status_history.tsv',sep='\t',index=False)
check.to_csv(directory / 'reproduced_timing.tsv',sep='\t')

successful = table[table.success & table.wall.gt(0)].pivot(index=['dataset','sample','condition','depth'],columns='tool',values='wall')
success_stats = []
cohort_to_type = {
    'GEUVADIS 267':'Bulk','MAGE 196':'Bulk',
    'GSE205796':'10x 3′','GSE120221':'10x 3′','GSE324622':'10x 3′','Minervina':'10x 5′',
}
def summarize(group, depth, rows):
    successful_sets = [('HLApost-OptiType', ['hlapost','optitype']),
                       ('all three', ['hlapost','optitype','arcashla'])]
    for label, members in successful_sets:
        matched = rows.dropna(subset=members)
        per_run = matched.optitype / matched.hlapost
        per_individual = per_run.groupby(['dataset','sample']).median()
        a,b,c = per_individual.quantile([.25,.5,.75])
        x,y,z = per_run.quantile([.25,.5,.75])
        success_stats.append(dict(group=group,depth=depth,success_set=label,
                                  n_runs=len(per_run),n_individuals=len(per_individual),
                                  individual_q1=a,individual_median=b,individual_q3=c,
                                  run_q1=x,run_median=y,run_q3=z,
                                  **{'median_'+t:matched[t].median() for t in members}))
for (group, depth), rows in successful.groupby(level=['dataset','depth']):
    summarize(group,depth,rows)
for (group, depth), rows in successful.groupby([successful.index.get_level_values('dataset').map(cohort_to_type),
                                               successful.index.get_level_values('depth')]):
    summarize(group,depth,rows)
paired = pd.DataFrame(success_stats)
paired.to_csv(directory / 'paired_runtime.tsv',sep='\t',index=False,float_format='%.5f')
print('Common success pooled / manuscript timing settings:')
print(paired[paired.group.isin(['Bulk','10x 3′','10x 5′']) & paired.depth.isin(['full','100','all','c10'])].round(3).to_string(index=False))
