"""Compute cohort-specific single-cell calibration with one archived JSON read per run."""
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
import json

from calibration import SINGLE, SC_DATA, prob, summarize, tidy_group, tsv

def load(task):
    cohort, tool, (sample, condition), rows = task
    path = SINGLE / sample / 'runs' / condition / tool / 'result.json'
    try:
        data = json.loads(path.read_text())
    except FileNotFoundError:
        data = {}
    records = []
    assert len(rows) == 3
    for row in rows:
        record = data.get(row['locus'])
        correct = int(row['score_g']) == 2
        if record is None:
            assert row['call'] == 'NO_CALL' and not correct, (path, row)
        else:
            assert row['call'] == ' + '.join(record['call']), (path, row)
        probability = prob(record['posterior']) if record else None
        records.append((cohort, tidy_group(condition), row['individual'], probability, correct))
    return records

def main():
    aggregate = []
    for cohort, name, tool in SC_DATA:
        runs = defaultdict(list)
        for row in tsv(SINGLE / name):
            if row['tool'] != tool or (cohort == 'GSE120221' and row['individual'] == 'Q'):
                continue
            runs[row['sample'],row['condition']].append(row)
        tasks = ((cohort,tool,key,rows) for key,rows in runs.items())
        print('Start', cohort, len(runs), flush=True)
        with ThreadPoolExecutor(max_workers=6) as executor:
            records = [row for collection in executor.map(load, tasks) for row in collection]
        summarize(records, f'{cohort}_calibration')
        aggregate.extend(records)
        print('End', cohort, len(records), flush=True)
    summarize(aggregate, 'sc_calibration')

if __name__ == '__main__':
    main()
