"""Recompute the paper supplement in a fresh directory from packaged observations."""
import argparse
import os
from pathlib import Path
import runpy
import sys

ROOT = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT / '05_Shared'))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=Path('reproduced'))
    parser.add_argument('--no-plots', action='store_true', help='Run all tables and notes only')
    args = parser.parse_args()
    dest = args.out.resolve()
    if not __debug__:
        parser.error("Run without -O so validation remains enabled.")
    if dest.exists() and (not dest.is_dir() or any(dest.iterdir())):
        parser.error("Choose a new or empty output folder.")
    dest.mkdir(parents=True, exist_ok=True)
    os.environ['HLAPOST_RESULTS_OUT'] = str(dest)
    os.environ.setdefault('MPLCONFIGDIR', str(dest / '.cache'))
    groups = [('01_Tables', 'Table_%02d', 11), ('03_Notes', 'Note_%d', 7)]
    if not args.no_plots:
        groups.append(('02_Figures', 'Figure_S%d', 4))
    for group, fmt, count in groups:
        for i in range(1, count + 1):
            name = fmt % i
            driver = ROOT / group / name / 'code' / 'reproduce.py'
            print('Running', name, flush=True)
            runpy.run_path(str(driver), run_name='__main__')
            if not any((dest / group / name).glob('*')):
                raise RuntimeError('No outputs for ' + name)
    from study import checks
    assert len(set(checks)) == len(checks) == 13
    print('PASS: 11 supplementary tables (13 panels) match Supplement.tex.')
    print('PASS: all seven note modules ran and wrote results.')
    if not args.no_plots:
        for i, name in enumerate(['Exons', 'Default_calls', 'Thresholds', 'Bulk_baselines'], 1):
            for ext in ('png', 'pdf'):
                if not (dest / '02_Figures' / f'Figure_S{i}' / f'{name}.{ext}').stat().st_size:
                    raise RuntimeError(f'Empty {name}.{ext}')
        print('PASS: Figures S1-S4 rendered and numerical series checked.')
    print('Recomputed outputs:', dest)


if __name__ == '__main__':
    main()
