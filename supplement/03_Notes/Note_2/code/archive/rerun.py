"""Portability wrapper for archived HLApost v6, with controlled sensitivity runs."""
import argparse
import csv
import json
import os
from collections import defaultdict
from pathlib import Path
import sys
import time
import numpy as np

ROOT = Path('/data/archive')
MAGE = ROOT / 'HLA_MAGE'
TRANSFER = ROOT / 'HLA/HLA_transfer_20261023'
REFDB = TRANSFER / '4_reference_db/arcashla/dat'
MIX = TRANSFER / '1_code_results_docs/bulk_graph_benchmark/results/beta_sim'
AUDIT = Path(__file__).resolve().parent
sys.path.insert(0, str(MAGE / 'scripts'))
import hlapost_frozen_v6 as wrapper
core = wrapper.B
core.IMGT_NUC = REFDB / 'IMGTHLA/hla_nuc.fasta'
core.FREQ_TSV = REFDB / 'info/hla_freq.tsv'
BASE_GRID, BASE_WEIGHTS = core.BETA.copy(), core.BETA_W.copy()

def set_grid(floor):
    if floor == .2:
        core.BETA, core.BETA_W = BASE_GRID, BASE_WEIGHTS
    else:
        core.BETA = np.round(np.arange(floor, 1 - floor + 1e-9, 0.05), 4)
        weights = (core.BETA * (1 - core.BETA)) ** 2
        core.BETA_W = weights / weights.sum()

def genotypes(evidence, use_prior=True):
    pattern, reference = evidence
    return {locus: core.genotype_locus(locus, pattern[locus], reference, use_prior=use_prior)
            for locus in core.LOCI}

def standard_candidates(prefix, reference, rare, pinned_extras=None):
    pattern, reads, pairs, assigned = wrapper.collect_evidence_keep(
        Path(f'{prefix}_R1.fq.gz'), Path(f'{prefix}_R2.fq.gz'), reference)
    first = genotypes((pattern, reference))
    extras = pinned_extras
    if extras is None:
        extras = {}
        for locus in core.LOCI:
            if first[locus] is not None:
                picked, _ = wrapper.retrieve(locus, reads[locus], first[locus]['call'], reference, rare, 10)
                if picked:
                    extras[locus] = [name for name, _ in picked]
    if extras:
        expanded = wrapper.extend_reference(reference, rare, extras)
        for locus, selected in extras.items():
            rare_rows = np.vstack([rare[locus]['ref'][rare[locus]['names'].index(name)] for name in selected])
            new_patterns = defaultdict(int)
            for count, key, aligns, max_mm in reads[locus].values():
                distance = wrapper.mm_at(rare_rows, aligns)
                encoded = np.where(distance <= max_mm, distance, -1).astype(np.int8)
                new_patterns[key + encoded.tobytes()] += count
            pattern[locus] = new_patterns
    else:
        expanded = reference
    return (pattern, expanded), first, extras, pairs, assigned

def tsv(path):
    with path.open() as file:
        return list(csv.DictReader(file, delimiter='\t'))

def retry_tsv_rows(progress, fields):
    completed = set()
    if progress.exists():
        completed = {(row[fields[0]], row[fields[1]]) for row in tsv(progress)}
    return completed

def call(result):
    return (' + '.join(result['call']) if result else '', result['posterior'] if result else '')

def run(mode):
    reference = core.build_reference()
    rare = wrapper.build_rare(reference)
    if mode == 'mage':
        priorities = ['ACB', 'GBR', 'FIN', 'YRI', 'CHB', 'GWD', 'IBS', 'PJL', 'ITU', 'PEL', 'CLM', 'GIH', 'CDX', 'LWK', 'BEB', 'KHV', 'PUR', 'ESN', 'CEU', 'STU', 'TSI', 'JPT', 'CHS', 'MXL', 'MSL', 'ASW']
        candidates = tsv(MAGE / 'truth/truth_mage_tagged.tsv')
        populations = dict.fromkeys(priorities, 0)
        selected = []
        for row in candidates:
            population = row['population']
            if population not in populations:
                raise ValueError(population)
            if populations[population] < 1:
                selected.append(row)
                populations[population] += 1
        fields = ['sample_id', 'cond', 'population', 'pairs', 'assigned', 'locus', 'base', 'base_p', 'flat', 'flat_p',
                  'first', 'rare_added', 'archived', 'archived_p']
        records = ((row, condition, MAGE / 'downsampled_reads' / row['sample_id'] / condition)
                   for row in selected for condition in ['n100_s1', 'n500_s1'])
    elif mode == 'beta':
        selected = [row for row in tsv(MIX / 'manifest.tsv') if row['depth'] == '200' and row['seed'] == '1'
                    and float(row['beta_target']) in {.02, .05, .10, .20, .50}]
        fields = ['mix', 'cond', 'depth', 'beta_target', 'beta_true', 'pairs', 'assigned', 'locus', 'allele_a', 'allele_b',
                  'base', 'base_p', 'wider', 'wider_p', 'first', 'rare_added']
        records = ((row, row['cond'], MIX / 'reads' / row['mix'] / row['cond']) for row in selected)
    if not selected:
        raise ValueError('Empty selection')
    progress = AUDIT / f'{mode}_rerun.tsv'
    completed = retry_tsv_rows(progress, fields)
    with progress.open('a', buffering=1) as out:
        writer = csv.DictWriter(out, fieldnames=fields, delimiter='\t')
        if out.tell() == 0:
            writer.writeheader()
        for row, condition, prefix in records:
            key = row[fields[0]]
            if (key, condition) in completed:
                continue
            start = time.monotonic()
            set_grid(.2)
            archived = None
            pinned = None
            if mode == 'mage':
                archived = json.loads((MAGE / 'runs' / key / condition / 'hlapost/result.json').read_text())
                pinned = {locus: [name for name, _ in info['added']]
                          for locus, info in archived['expansion'].items() if info['added']}
            evidence, first, extras, pairs, assigned = standard_candidates(prefix, reference, rare, pinned)
            defaults = genotypes(evidence)
            if mode == 'beta':
                set_grid(.05)
                locus = row['locus']
                extended = genotypes(evidence)
                iter_results = [(locus, extended[locus], None)]
            else:
                flat = genotypes(evidence, use_prior=False)
                assert (pairs, assigned) == (archived['n_pairs'], archived['n_assigned'])
                assert all((first[locus] and first[locus]['call']) == archived['pass1_call'][locus] for locus in core.LOCI)
                iter_results = [(locus, flat[locus], archived[locus]) for locus in core.LOCI]
            for locus, alternative, old in iter_results:
                rec = {field: row[field] for field in fields if field in row}
                rec.update(cond=condition, pairs=pairs, assigned=assigned, locus=locus)
                rec['base'], rec['base_p'] = call(defaults[locus])
                new = 'wider' if mode == 'beta' else 'flat'
                rec[new], rec[f'{new}_p'] = call(alternative)
                rec['first'], _ = call(first[locus])
                rec['rare_added'] = json.dumps(extras.get(locus, []))
                if mode == 'mage':
                    rec['archived'], rec['archived_p'] = call(old)
                    assert rec['base'] == rec['archived']
                    assert rec['base_p'] == rec['archived_p'] or abs(rec['base_p'] - rec['archived_p']) < 1e-9
                writer.writerow(rec)
            print(key, condition, round(time.monotonic() - start, 2), flush=True)

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=['beta', 'mage'])
    run(ap.parse_args().mode)
