"""Recompute genotype reliability bins and threshold accuracy from archived predictions."""
from collections import defaultdict
import csv
import json
from math import isfinite
from pathlib import Path
from statistics import mean

OUTPUT = Path(__file__).resolve().parent
BULK = Path('/data/project/HLA_tool_benchmark_portable_20261108/analysis/existing_predictions')
SINGLE = Path('/data/archive/HLA/HLA_transfer_20261023/1_code_results_docs/sc_benchmark/results')
BULK_DATA = [('GEUVADIS', 'geuvadis267_predictions_all.tsv'), ('MAGE', 'mage196_predictions_all.tsv')]
SC_DATA = [
    ('GSE205796', 'sc_scores_GSE205796.tsv', 'hlapost_imp'),
    ('GSE120221', 'gse120221_test/scores.tsv', 'hlapost_f11'),
    ('GSE324622', 'gse324622_test/scores.tsv', 'hlapost_f11'),
    ('Minervina', 'minervina_test/scores.tsv', 'hlapost_imp'),
]
BINS = (0, .5, .7, .9, .95, .99, 1)
THRESHOLDS = (0, .5, .7, .9, .95, .99)

def tsv(path):
    with path.open() as file:
        return list(csv.DictReader(file, delimiter='\t'))

def tidy_group(condition):
    return condition.split('_')[0].removeprefix('n')

def prob(value):
    if value != '':
        result = float(value)
        if isfinite(result):
            assert -1e-15 <= result <= 1 + 1e-15
            return min(1, max(0, result))
    return None

def bulk():
    for cohort, name in BULK_DATA:
        for row in tsv(BULK / name):
            if row['tool'] == 'hlapost':
                assert row['truth']
                probability = prob(row['posterior'])
                assert (probability is None) == (row['nocall'] == 'True')
                yield cohort, tidy_group(row['cond']), row['individual'], probability, int(row['score']) == 2

def single():
    for cohort, name, tool in SC_DATA:
        for row in tsv(SINGLE / name):
            if row['tool'] != tool or (cohort == 'GSE120221' and row['individual'] == 'Q'):
                continue
            score = int(row['score_g'])
            path = SINGLE / row['sample'] / 'runs' / row['condition'] / tool / 'result.json'
            if path.exists():
                locus = json.loads(path.read_text())[row['locus']]
                if locus:
                    assert row['call'] == ' + '.join(locus['call']), (row, locus['call'])
                else:
                    assert row['call'] == 'NO_CALL' and score == 0
                probability = prob(locus['posterior']) if locus else None
            else:
                assert row['call'] == 'NO_CALL' and score == 0, row
                probability = None
            yield cohort, tidy_group(row['condition']), row['individual'], probability, score == 2

def write(name, records):
    with (OUTPUT / name).open('w') as f:
        writer = csv.DictWriter(f, fieldnames=list(records[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(records)

def summarize(data, stem):
    groups = defaultdict(list)
    for cohort, budget, individual, probability, correct in data:
        groups[cohort, budget].append((individual, probability, correct))
    by_threshold, by_bin = [], []
    for (cohort, budget), group in groups.items():
        called = [(post, correct) for _, post, correct in group if post is not None]
        common = dict(cohort=cohort, budget=budget, persons=len({r[0] for r in group}), total_loci=len(group))
        for threshold in THRESHOLDS:
            observed = [(post, ok) for post, ok in called if post >= threshold]
            count = len(observed)
            correct = sum(ok for _, ok in observed)
            by_threshold.append(dict(**common, no_posterior=len(group)-len(called), threshold=threshold,
                                     retained=count, incorrect=count-correct, call_rate=count/len(group),
                                     genotype_accuracy=correct/count if count else ''))
        for lo, hi in zip(BINS[:-1], BINS[1:]):
            observed = [(post, ok) for post, ok in called if lo <= post <= hi and (post < hi or hi == 1)]
            n = len(observed)
            correct = sum(ok for _, ok in observed)
            by_bin.append(dict(**common, lower=lo, upper=hi, n=n,
                               mean_posterior=mean(p for p, _ in observed) if n else '',
                               incorrect=n-correct, observed_error=(n-correct)/n if n else ''))
        assert len(called) == sum(row['n'] for row in by_bin[-(len(BINS)-1):])
    write(f'{stem}_threshold.tsv', by_threshold)
    write(f'{stem}_bins.tsv', by_bin)
    for row in by_threshold:
        if row['threshold'] in (0, .99):
            print(row)

if __name__ == '__main__':
    summarize(bulk(), 'bulk_calibration')
    summarize(single(), 'single_calibration')
