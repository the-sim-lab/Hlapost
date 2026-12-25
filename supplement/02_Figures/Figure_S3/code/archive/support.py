from common import *
import json,concurrent.futures
jobs={}
for ds,r in sc():
 s,c=r['sample'],r['condition']
 jobs[ds,s,c]=S/'results'/s/'runs'/c
for f in (A/'existing_predictions').glob('*predictions_all.tsv'):
 ds='MAGE' if f.name.startswith('mage') else 'GEUVADIS'
 root=Path('/data/archive/HLA_MAGE/runs') if ds=='MAGE' else B/'results/frozen_large/runs'
 for r in rows(f):
  s,c=r['sample'],r['cond'];jobs[ds,s,c]=root/s/c
def read(key):
 p=jobs[key];o=g=None
 try:
  f=next((p/'optitype').glob('*/*result.tsv'))
  with f.open() as h:o=float(next(csv.DictReader(h,delimiter='\t'))['Objective'])
 except (StopIteration,ValueError,KeyError):pass
 try:g=json.loads(next((p/'arcashla').glob('*.genes.json')).read_text())
 except (StopIteration,ValueError):g={}
 return list(key)+[o]+[g.get(l,[None])[0] for l in 'ABC']
path=Path('raw/support.tsv')
done={tuple(list(r.values())[:3]) for r in rows(path)} if path.exists() else set()
with path.open('a') as h,concurrent.futures.ThreadPoolExecutor(4) as pool:
 w=csv.writer(h,delimiter='\t')
 if not done:w.writerow('dataset sample condition objective A B C'.split())
 for row in pool.map(read,[k for k in jobs if k not in done]):w.writerow(row);h.flush()
print(len(jobs))
