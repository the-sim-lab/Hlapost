"""Score caller JSONs against independent genotypes and summarize call rate and accuracy."""
import argparse
import csv
import json
import math
import re
from collections import defaultdict
from pathlib import Path

from .resources import reference_dir
LOCI = ('A', 'B', 'C')


def rows(path, fields):
    with path.open(encoding='utf-8-sig', newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        if not set(fields) <= set(reader.fieldnames or ()):
            raise ValueError(f'{path} requires columns: {", ".join(fields)}')
        yield from reader


def allele(value, locus):
    value = value.strip().removeprefix('HLA-')
    if not re.fullmatch(locus + r'\*\d+(?::\d+){1,3}[A-Z]?', value):
        raise ValueError(f'Expected a locus-qualified HLA allele at {locus}, got {value!r}')
    return value


def group_map():
    groups = defaultdict(set)
    with (reference_dir() / 'hla_nom_g.txt').open() as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            locus, members, group = line.strip().split(';')
            for member in members.split('/'):
                two = locus + ':'.join(member.split(':')[:2])
                groups[two].add(locus + group if group else two)
    return groups


def tags(value, groups):
    if value.endswith('G'):
        return {value}
    two = ':'.join(value.split(':')[:2])
    return groups.get(two, {two})


def truth_tags(raw, locus, groups):
    result = set()
    for name in raw.split('/'):
        name = name.strip().removeprefix('HLA-')
        if re.fullmatch(locus + r'\*\d+(?::xx)?', name):
            prefix = name.split(':')[0] + ':'
            result.add(prefix)
        else:
            result.update(tags(allele(name, locus), groups))
    return result


def score_call(call, truth, groups):
    first, second = (tags(a, groups) | {a.split(':')[0] + ':'} for a in call)
    left, right = truth
    return max(int(bool(first & left)) + int(bool(second & right)),
               int(bool(second & left)) + int(bool(first & right)))


def evaluate(manifest, truth_file):
    groups = group_map()
    truth = {}
    for r in rows(truth_file, ('sample', 'locus', 'allele1', 'allele2')):
        key = (r['sample'], r['locus'])
        if key in truth or key[1] not in LOCI:
            raise ValueError(f'Duplicate or invalid truth locus {key}')
        truth[key] = [truth_tags(r[col], key[1], groups)
                      for col in ('allele1', 'allele2')]
    records = []
    seen = set()
    for r in rows(manifest, ('cohort','protocol','sample','input','replicate','tool','json')):
        level = r['input'].strip().lower()
        level = 'full' if level == 'full' else str(int(level))
        if level != 'full' and int(level) <= 0:
            raise ValueError('Input must be a positive integer or full')
        key = (r['cohort'], r['protocol'], r['sample'], level, r['replicate'], r['tool'])
        if key in seen or not all(key) or r['protocol'] not in ('3prime','5prime','bulk'):
            raise ValueError(f'Duplicate or invalid manifest row {key}')
        seen.add(key)
        path = manifest.parent / r['json']
        data = json.loads(path.read_text())
        if not set(LOCI) <= data.keys():
            raise ValueError(f'{path} must define A, B, C; use null for an evaluated no-call.')
        if not any((r['sample'], loc) in truth for loc in LOCI):
            raise ValueError(f"No reference genotypes for sample {r['sample']}")
        for loc in LOCI:
            if (r['sample'], loc) not in truth:
                continue
            rec = data[loc] or {}
            call = rec.get('call')
            rank = rec.get('posterior') if r['tool'].lower() == 'hlapost' else rec.get('support')
            matches = 0
            if call:
                if not isinstance(call, list) or len(call) != 2:
                    raise ValueError(f'{path} {loc}: expected two alleles; repeat an explicitly homozygous call.')
                call = [allele(a, loc) for a in call]
                matches = score_call(call, truth[r['sample'], loc], groups)
                if rank is not None:
                    rank = float(rank)
                    if not math.isfinite(rank):
                        raise ValueError(f'Invalid support in {path} for {loc}')
            records.append((*key, loc, ' + '.join(call) if call else 'NO_CALL', matches, rank if call else None))
    if not records:
        raise ValueError('No evaluated samples matched the reference genotypes.')
    return records


def summary(evaluated, called, matches):
    return [evaluated, called, matches, 100 * called / evaluated,
            50 * matches / called if called else None, 50 * matches / evaluated]


def aggregate(records, cohort=False):
    grouped = defaultdict(list)
    for ds, protocol, sample, level, replicate, tool, loc, call, matches, rank in records:
        key = (ds, protocol, tool, level) if cohort else (protocol, tool, level)
        grouped[key].append((call, matches, rank))
    default, thresholds = [], []
    for key, entries in sorted(grouped.items()):
        called = [(matches, rank) for call, matches, rank in entries if call != 'NO_CALL']
        default.append([*key, *summary(len(entries), len(called), sum(m for m, _ in called))])
        if cohort:
            continue
        ties = defaultdict(list)
        for matches, rank in called:
            if rank is not None:
                ties[rank].append(matches)
        kept = correct = 0
        for rank, scores in sorted(ties.items(), reverse=True):
            kept += len(scores)
            correct += sum(scores)
            thresholds.append([*key, rank, *summary(len(entries), kept, correct)])
    return default, thresholds


def save(path, fields, records):
    with path.open('w', newline='') as f:
        w = csv.writer(f, delimiter='\t')
        w.writerow(fields)
        w.writerows(records)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--manifest', required=True, type=Path)
    p.add_argument('--truth', required=True, type=Path)
    p.add_argument('--out', required=True, type=Path)
    args = p.parse_args()
    recs = evaluate(args.manifest, args.truth)
    default, thresholds = aggregate(recs)
    cohorts, _ = aggregate(recs, cohort=True)
    args.out.mkdir(parents=True, exist_ok=True)
    save(args.out / 'locus_scores.tsv', ['cohort','protocol','sample','input','replicate','tool',
         'locus','call','matched_alleles','support'], recs)
    keys = ['protocol','tool','input']
    metrics = ['evaluated','called','matched_alleles','call_pct','accuracy_among_calls_pct','accuracy_all_pct']
    save(args.out / 'default_calls.tsv', keys + metrics, default)
    save(args.out / 'retention.tsv', keys + ['minimum_support'] + metrics, thresholds)
    save(args.out / 'by_cohort.tsv', ['cohort'] + keys + metrics, cohorts)


if __name__ == '__main__':
    main()
