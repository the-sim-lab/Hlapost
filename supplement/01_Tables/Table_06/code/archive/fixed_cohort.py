import csv
from pathlib import Path

import numpy as np
import pandas as pd

transfer = Path('/data/archive/HLA/HLA_transfer_20261023/1_code_results_docs/sc_benchmark/results')
deposit = Path('/data/archive/HLApost_data_deposit_v1/benchmark/sc_by_read_length.csv')
directory = Path(__file__).parent
tools = ['hlapost', 'optitype', 'arcashla']
budgets = ['all', 'c200', 'c100', 'c50', 'c20', 'c10']
cohorts = [
    ('GSE205796','sc_scores_GSE205796.tsv','hlapost_imp'),
    ('GSE120221','gse120221_test/scores.tsv','hlapost_f11'),
    ('GSE324622','gse324622_test/scores.tsv','hlapost_f11'),
    ('Minervina','minervina_test/scores.tsv','hlapost_imp'),
]
results = []
for dataset, path, hlapost in cohorts:
    scores = pd.read_csv(transfer / path, sep='\t')
    scores = scores.assign(dataset=dataset, tool=scores.tool.replace({hlapost: 'hlapost'}))
    scores = scores[scores.tool.isin(tools)]
    if dataset == 'GSE120221':
        scores = scores[scores.individual != 'Q']
    for sample, rows in scores.groupby('sample'):
        with (transfer / sample / 'subsets.tsv').open() as handle:
            handle.readline()
            subset = {r['condition']: int(r['cells']) for r in csv.DictReader(handle, delimiter='\t')}
        assert rows.set_index('condition').cells.to_dict() == subset, sample
        assert set(rows.condition) == {'all_umi'} | {
            f'{budget}_s{seed}_umi' for budget in budgets[1:] for seed in (1, 2)
            if int(budget[1:]) < subset['all_umi']
        }, sample
    results.append(scores)
scores = pd.concat(results, ignore_index=True)
assert set(scores.locus) == {'A','B','C'}
assert not scores.duplicated(['dataset','individual','condition','tool','locus']).any()
assert set(scores.score_g) <= {0,1,2}
score_counts = scores.groupby(['dataset','individual','condition']).size().unique()
assert list(score_counts) == [9], score_counts
runs = scores.assign(depth=scores.condition.str.split('_').str[0], acc=scores.score_g/2)
accuracy = runs.groupby(['dataset','individual','depth','tool']).acc.mean().unstack()
all_cells = scores[scores.condition == 'all_umi'].groupby(['dataset','individual']).cells.first()
fixed_members = set(all_cells[all_cells > 200].index)
assert set(accuracy.xs('c200',level='depth').index) == fixed_members
print('Fixed cohort composition', all_cells[all_cells > 200].groupby(level='dataset').size().to_dict())
print('Exactly 200 available', all_cells[all_cells == 200].groupby(level='dataset').size().to_dict())

groups = [
    ("90 bp, 10x 5' (Minervina 19)", {'Minervina'}),
    ("98 bp, 10x 3' v2 (GSE120221 19)", {'GSE120221'}),
    ("150 bp, 10x 3' v3.1 (GSE205796+GSE324622 316)", {'GSE205796','GSE324622'}),
    ("10x 3' pooled (335)", {'GSE205796','GSE120221','GSE324622'}),
    ("single cell pooled (354)", {name for name, _, _ in cohorts}),
]
published = pd.read_csv(deposit).set_index(['group','depth'])
rng = np.random.default_rng(20261122)
reproduced = 0
fixed_results = []
for group, datasets in groups:
    for budget in budgets:
        available = accuracy.xs(budget,level='depth')
        available = available[available.index.get_level_values('dataset').isin(datasets)]
        assert not available.isna().any().any()
        target = published.loc[group,budget]
        assert len(available) == target['n']
        for tool in tools:
            assert np.isclose(available[tool].mean(), target[tool], atol=1e-12)
        assert np.isclose(100*(available.hlapost - available.optitype).mean(), target['diff'], atol=1e-12)
        reproduced += 1
        fixed = available.loc[available.index.isin(fixed_members)]
        assert len(fixed) == len(accuracy.xs('c200',level='depth').loc[
            lambda x: x.index.get_level_values('dataset').isin(datasets)])
        differences = 100 * (fixed.hlapost - fixed.optitype).to_numpy()
        means = differences[rng.integers(len(differences), size=(2000,len(differences)))].mean(axis=1)
        lower, upper = np.quantile(means, [0.025, 0.975])
        fixed_results.append(dict(group=group,depth=budget,n=len(fixed),
            **dict(100*fixed[tools].mean()), contrast=differences.mean(), lower=lower, upper=upper))
print('Reproduced published rows:',reproduced)
output = pd.DataFrame(fixed_results)
output.to_csv(directory / 'fixed_sc_cohorts.tsv',sep='\t',index=False,float_format='%.6f')
print(output.loc[output.group.isin([groups[0][0],groups[3][0]])].round(3).to_string(index=False))
