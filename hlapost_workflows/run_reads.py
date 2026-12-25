#!/usr/bin/env python3
"""Extract HLA reads and run HLApost on paired bulk or one donor's 10x library."""
import argparse
from contextlib import ExitStack
import fcntl
import gzip
import hashlib
from itertools import zip_longest
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


from .resources import ASSETS, reference_dir


def extraction_panel(reference, cache):
    builder = ASSETS / 'build_reference.py'
    fasta = reference / 'hla_nuc.fasta'
    digest = hashlib.sha256(builder.read_bytes())
    with fasta.open('rb') as source:
        for block in iter(lambda: source.read(1 << 20), b''):
            digest.update(block)
    cache.mkdir(parents=True, exist_ok=True)
    target = cache / digest.hexdigest()
    panel = target / 'candidates_ABC.fasta'
    with (cache / (target.name + '.lock')).open('a') as lock:
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX)
        if target.exists():
            for suffix in ('', '.amb', '.ann', '.bwt', '.pac', '.sa'):
                if not Path(str(panel) + suffix).is_file():
                    raise ValueError(f'Incomplete BWA index in {target}. Use a fresh --cache-dir.')
            return panel
        with tempfile.TemporaryDirectory(dir=cache) as tmp:
            index = Path(tmp) / 'index'
            subprocess.run([sys.executable, builder, '--input', fasta, '--out-dir', index], check=True)
            combined = index / panel.name
            with combined.open('wb') as out:
                for locus in 'ABC':
                    with (index / f'candidates_{locus}.fasta').open('rb') as part:
                        shutil.copyfileobj(part, out)
            subprocess.run(['bwa', 'index', combined], check=True)
            index.rename(target)
    return panel


def open_input(path):
    return gzip.open(path, 'rt', encoding='ascii') if path.suffix == '.gz' else path.open(encoding='ascii')


def fastq_records(stream):
    for header in stream:
        seq, plus, qual = (stream.readline().rstrip('\r\n') for _ in range(3))
        if not header.startswith('@') or not seq or not plus.startswith('+') or len(qual) != len(seq):
            raise ValueError(f'Invalid FASTQ record in {stream.name}: {header[:80].strip()}')
        yield header.rstrip('\r\n'), seq, plus, qual


def name_of(header):
    name = header[1:].split()[0]
    return name[:-2] if name.endswith(('/1', '/2')) else name


def donor_barcodes(path):
    with open_input(path) as stream:
        rows = [line.strip().upper() for line in stream if line.strip()]
    barcodes = set()
    gem_groups = set()
    for row in rows:
        barcode, sep, group = row.partition('-')
        if len(barcode) != 16 or set(barcode) - set('ACGT') or (sep and not group.isdigit()):
            raise ValueError(f'Expected one 16-base 10x barcode per line, optionally with a numeric GEM suffix: {row}')
        if sep:
            gem_groups.add(group)
        barcodes.add(barcode)
    if not barcodes or len(gem_groups) > 1:
        raise ValueError('Use a nonempty barcode list from one donor and one library/GEM group per run.')
    return barcodes


def primary_alignments(sam):
    for line in sam:
        if line.startswith('@'):
            continue
        name, flag, _ = line.split('\t', 2)
        flag = int(flag)
        if not flag & 0x900:
            yield name, flag


def extract(args, panel, out, allowed):
    single = args.mode == '10x'
    inputs = [args.r2] if single else [args.r1, args.r2]
    command = ['bwa', 'mem', '-t', str(args.threads), str(panel), *map(str, inputs)]
    stats = dict(input_pairs=0, hla_matches=0, retained=0)
    seen = {}
    if single:
        stats.update(outside_barcodes=0, duplicate_umis=0)
    with ExitStack() as files:
        r1, r2 = [files.enter_context(open_input(path)) for path in (args.r1, args.r2)]
        names = ['hla_cdna.fq.gz'] if single else ['hla_R1.fq.gz', 'hla_R2.fq.gz']
        writers = [files.enter_context(gzip.open(out / n, 'wt', compresslevel=4)) for n in names]
        log = files.enter_context((out / 'bwa.log').open('w'))
        # BWA-MEM emits primary records in input order, including unmapped reads.
        # Consume SAM as a stream and verify its IDs against the original FASTQs.
        with subprocess.Popen(command, stdout=subprocess.PIPE, stderr=log, text=True, encoding='ascii') as bwa:
            try:
                calls = primary_alignments(bwa.stdout)
                for first, second in zip_longest(fastq_records(r1), fastq_records(r2)):
                    if first is None or second is None or name_of(first[0]) != name_of(second[0]):
                        raise ValueError('R1 and R2 FASTQ record counts or IDs differ.')
                    rid = name_of(second[0])
                    stats['input_pairs'] += 1
                    kept = False
                    for mate_flag in ((0,) if single else (0x40, 0x80)):
                        name, flag = next(calls, (None, 0))
                        if name != rid or (mate_flag and not flag & mate_flag):
                            raise ValueError(f'BWA output does not match input record {rid}.')
                        if not (flag & 4):
                            kept = True
                    if not kept:
                        continue
                    stats['hla_matches'] += 1
                    if single:
                        end = 16 + args.umi_length
                        if len(first[1]) < end:
                            raise ValueError(f'Barcode read {rid} is shorter than {end} bases.')
                        barcode, umi = first[1][:16].upper(), first[1][16:end].upper()
                        if barcode not in allowed:
                            stats['outside_barcodes'] += 1
                            continue
                        umis = seen.setdefault(barcode, set())
                        if umi in umis:
                            stats['duplicate_umis'] += 1
                            continue
                        umis.add(umi)
                        writers[0].write(f'@{rid}_{barcode}_{umi}\n{second[1]}\n+\n{second[3]}\n')
                    else:
                        for writer, record in zip(writers, (first, second)):
                            writer.write('\n'.join(record) + '\n')
                    stats['retained'] += 1
                if next(calls, None) is not None:
                    raise ValueError('BWA produced more primary alignments than expected.')
                if bwa.wait():
                    raise RuntimeError('BWA-MEM failed.')
            finally:
                bwa.stdout.close()
                if bwa.poll() is None:
                    bwa.terminate()
    if single:
        stats['cells_retained'] = len(seen)
    (out / 'extraction.json').write_text(json.dumps(stats, indent=2) + '\n')
    return [out / n for n in names]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=['bulk', '10x'])
    parser.add_argument('--r1', required=True, type=Path, help='Bulk mate 1 or 10x barcode+UMI FASTQ')
    parser.add_argument('--r2', required=True, type=Path, help='Bulk mate 2 or 10x cDNA FASTQ')
    parser.add_argument('--out', required=True, type=Path, help='New sample output directory')
    parser.add_argument('--extract-only', action='store_true', help='Write filtered FASTQ(s) and counts, then stop')
    parser.add_argument('--threads', type=int, default=4, help='BWA-MEM threads (default: 4)')
    parser.add_argument('--cache-dir', type=Path, help='Index cache shared across runs (default: beside output)')
    parser.add_argument('--genotype', help='Optional fixed genotype for expression, e.g. A*02:01,A*29:02')
    parser.add_argument('--barcodes', type=Path, help='10x: one barcode per line for one donor and library')
    parser.add_argument('--umi-length', type=int, choices=(10, 12), help='10x: UMI bases after the 16-base barcode')
    args = parser.parse_args()
    if args.mode == '10x' and not (args.barcodes and args.umi_length):
        parser.error('10x requires --barcodes and --umi-length.')
    if args.mode == 'bulk' and (args.barcodes or args.umi_length):
        parser.error('--barcodes and --umi-length apply only to 10x.')
    if args.threads < 1 or args.out.exists() or not all(p.is_file() for p in (args.r1, args.r2)):
        parser.error('Provide two existing FASTQs, a new --out path and a positive --threads value.')
    if not shutil.which('bwa'):
        parser.error('BWA (bwa mem) must be on PATH.')
    if args.extract_only and args.genotype:
        parser.error('--genotype applies only when running inference.')
    if not args.extract_only:
        __import__('numpy')  # Check the caller dependency before processing the FASTQs.
    allowed = donor_barcodes(args.barcodes) if args.barcodes else None
    ref = reference_dir()
    out = args.out.resolve()
    out.parent.mkdir(parents=True, exist_ok=True)
    panel = extraction_panel(ref, args.cache_dir or out.parent / '.hlapost-index')
    env = dict(os.environ, HLAPOST_REFERENCE_DIR=str(ref), PYTHONDONTWRITEBYTECODE='1',
               OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1')
    with tempfile.TemporaryDirectory(dir=out.parent, prefix='.hlapost-run-') as tmp:
        stage = Path(tmp) / 'sample'
        stage.mkdir()
        try:
            fastqs = extract(args, panel, stage, allowed)
        except (OSError, ValueError, RuntimeError):
            log = stage / 'bwa.log'
            if log.is_file():
                with log.open('rb') as stderr:
                    stderr.seek(max(0, log.stat().st_size - 2000))
                    print(stderr.read().decode(errors='replace'), file=sys.stderr)
            raise
        if not args.extract_only:
            read_args = ['--r1', fastqs[0]]
            if args.mode == 'bulk':
                read_args += ['--r2', fastqs[1]]
                subprocess.run([sys.executable, '-m', 'hlapost', *read_args, '--out', stage/'genotype.json'],
                               env=env, check=True)
                result = 'expression.json'
            else:
                read_args.append('--single')
                env.update(HLAPOST_IMPUTE_PARTIAL='1', HLAPOST_GLEVEL='1')
                result = 'genotype_expression.json'
            if args.genotype:
                read_args += ['--genotype', args.genotype]
            subprocess.run([sys.executable, '-m', 'hlapost_beta', *read_args, '--out', stage/result],
                           env=env, check=True)
        stage.rename(out)
    print(f'Results: {out}')


def cli():
    try:
        main()
    except (OSError, ValueError, RuntimeError, ImportError, subprocess.CalledProcessError) as error:
        sys.exit(str(error))


if __name__ == '__main__':
    cli()
