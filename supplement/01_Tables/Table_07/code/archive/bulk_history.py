from collections import Counter
import csv
from pathlib import Path
from statistics import median, quantiles
import re

vol = Path('/data/archive')
bgeo = vol / 'HLA/HLA_transfer_20261023/1_code_results_docs/bulk_graph_benchmark/results/frozen_large/status'
mage = vol / 'HLA_MAGE/logs/typing_status'
pattern = re.compile(r'^(\S+) (\S+) (\S+) exit=(\d+)')
for d,p in [('GEUVADIS',bgeo),('MAGE',mage)]:
    summary = Counter()
    for path in p.glob('task_status_*.txt'):
        phase = 'initial' if re.fullmatch(r'task_status_\d+\.txt',path.name) else 'retry'
        for line in path.read_text().splitlines():
            found = pattern.match(line)
            if found:
                sample, condition, tool, status = found.groups()
                summary[phase,condition,tool,status] += 1
    print(d)
    for row,n in sorted(summary.items()):
        if row[-1] != '0' or row[0]=='retry' or row[1]=='full':
            print(*row, n)

p = Path('/data/project/HLA_tool_benchmark_portable_20261108/analysis/existing_predictions')
results={}
for cohort in ('geuvadis267','mage196'):
    for row in csv.DictReader((p / f'{cohort}_predictions_all.tsv').open(),delimiter='\t'):
        if row['locus']=='A' and row['cond'] in {'full','n100_s1','n100_s2'}:
            d=results.setdefault((cohort,row['sample'],row['cond']),{})
            d[row['tool']]=float(row['wall_s']) if row['exit']=='0' else None
for setting, conds in [('full',{'full'}),('100',{'n100_s1','n100_s2'})]:
    values={}
    nruns=0
    for (c,s,cond), times in results.items():
        if cond in conds and None not in times.values():
            assert len(times)==3
            values.setdefault((c,s),[]).append(times['optitype']/times['hlapost'])
            nruns+=1
    q=quantiles([median(v) for v in values.values()],method='inclusive')
    print(setting, 'n_runs',nruns,'n_individuals',len(values),'individual speedup quartiles',q)
