"""Audit held-out candidate recall using the exact frozen v6 reference and retrieval logs."""
from collections import defaultdict
import csv
from functools import lru_cache
import json
from itertools import chain
from pathlib import Path

from calibration import BULK, BULK_DATA, tidy_group, tsv
from rerun import AUDIT, core, MAGE, wrapper

GOUPS = defaultdict(set)
for line in (MAGE / 'scripts/hla_nom_g.txt').read_text().splitlines():
    if not line.startswith('#'):
        locus, alleles, group = line.split(';')
        for allele in alleles.split('/'):
            two_fields = locus + ':'.join(allele.split(':')[:2])
            GOUPS[two_fields].add(locus + group if group else two_fields)

@lru_cache(maxsize=None)
def parse_truth(text):
    haps = []
    for pos in text.split(';'):
        haps.append(frozenset(a.strip()[:-3] if a.strip().endswith(':xx') else ':'.join(a.strip().split(':')[:2])
                              for a in pos.split('/')))
    assert len(haps) == 2 and all(haps)
    return tuple(haps)

@lru_cache(maxsize=None)
def groups(name):
    return GOUPS.get(name, {name})

@lru_cache(maxsize=None)
def match(call, hap, resolution):
    if call in hap or any(':' not in t and call.startswith(t + ':') for t in hap):
        return True
    return resolution == 'g' and any(groups(call) & groups(t) for t in hap if ':' in t)

def pairing(calls, haps, outside, resolution):
    if not calls or calls == ['NO_CALL']:
        return (0, 0)
    call_a, call_b = (calls * 2)[:2]
    options = []
    for a,b in [(call_a, call_b), (call_b, call_a)]:
        m = (match(a, haps[0], resolution), match(b, haps[1], resolution))
        options.append((sum(m), sum(ok for ok, is_out in zip(m, outside) if is_out)))
    return max(options)

def run():
    reference = core.build_reference()
    rare = wrapper.build_rare(reference)
    common = {l: tuple(name for name,g in zip(reference['names'],reference['genes']) if g == l) for l in core.LOCI}
    print({l:(len(common[l]), len(rare[l]['names'])) for l in core.LOCI}, flush=True)
    catalogue = {l: frozenset(rare[l]['names']) for l in core.LOCI}
    @lru_cache(maxsize=None)
    def check_locus(locus, hap, resolution):
        base = any(match(a, hap, resolution) for a in common[locus])
        eligible = not base and any(match(a, hap, resolution) for a in catalogue[locus])
        return (base,eligible)
    data = defaultdict(lambda: [0] * 14)
    for cohort, file in BULK_DATA:
        for row in tsv(BULK/file):
            if row['tool'] != 'hlapost':
                continue
            locus = row['locus']
            haps = parse_truth(row['truth'])
            expansion = json.loads(row['rare_added'] or '[]')
            assert set(expansion) <= catalogue[locus]
            for resolution in ('g', 'two_field'):
                key = (cohort, tidy_group(row['cond']), resolution)
                counter = data[key]
                results = tuple(check_locus(locus, hap, resolution) for hap in haps)
                base = tuple(check[0] for check in results)
                outside = tuple(not there for there in base)
                eligible = sum(check[1] for check in results)
                retrieval = tuple(any(match(a, hap, resolution) for a in expansion) for hap in haps)
                expanded_candidate = tuple(x or y for x,y in zip(base,retrieval))
                c, rare_correct = pairing(row['call'].split(' + '), haps, outside, resolution)
                if resolution == 'g':
                    assert c == int(row['score']), (row, c)
                new_coverage = sum(there and out_of_set for there, out_of_set in zip(retrieval, outside))
                assert new_coverage <= eligible
                count_correct_common = c - rare_correct
                stats = [1, sum(base), sum(expanded_candidate), sum(outside), eligible, new_coverage,
                         rare_correct, count_correct_common, bool(expansion), len(expansion),
                         all(base), all(expanded_candidate), c==2 and any(outside), c==2 and all(base)]
                for i,x in enumerate(stats):
                    counter[i] += x
    fields = ('loci','allele_copies_in_common','allele_copies_in_expanded','allele_copies_outside_common',
              'outside_copies_eligible','outside_copies_retrieved','outside_copies_correctly_called',
              'common_copies_correctly_called','loci_with_expansion','number_total_added',
              'loci_with_both_candidates_common','loci_with_both_candidates_expanded',
              'exact_genotypes_outside_common','exact_genotypes_wholly_common')
    with (AUDIT/'bulk_candidate_recall.tsv').open('w') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(('cohort','budget','resolution',*fields))
        for key, counts in data.items():
            assert counts[1] + counts[3] == counts[0] * 2
            assert counts[2] == counts[1] + counts[5]
            assert counts[6] <= counts[5]
            writer.writerow((*key, *counts))
    print((AUDIT/'bulk_candidate_recall.tsv').read_text())

if __name__ == '__main__':
    run()
