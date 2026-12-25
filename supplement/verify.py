"""Check the package inventory before running an analysis. Python standard library only."""
from pathlib import Path
import hashlib
ROOT=Path(__file__).resolve().parent
files=(ROOT/'SHA256SUMS.txt').read_text(encoding='utf-8').splitlines()
failed=[]
for line in files:
    digest,name=line.split('  ',1)
    item=ROOT/name
    if not item.is_file() or hashlib.sha256(item.read_bytes()).hexdigest()!=digest:
        failed.append(name)
if failed:raise SystemExit('Missing or changed files: '+', '.join(failed))
print('Verified',len(files),'files.')
