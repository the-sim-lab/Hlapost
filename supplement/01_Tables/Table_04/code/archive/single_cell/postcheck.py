from common import *
import json,concurrent.futures
jobs={}
for ds,r in sc():
 if r['tool']=='hlapost':jobs[ds,r['sample'],r['condition']]='hlapost_f11' if ds in ['GSE324622','GSE120221'] else 'hlapost_imp'
def get(k):
 ds,s,c=k
 data=json.loads((S/'results'/s/'runs'/c/jobs[k]/'result.json').read_text())
 return [list(k)+[l,data[l]['posterior'] if data[l] else ''] for l in 'ABC']
with open('raw/archive.tsv','w') as h,concurrent.futures.ThreadPoolExecutor(4) as pool:
 w=csv.writer(h,delimiter='\t');w.writerow(['dataset','sample','condition','locus','original_posterior'])
 for batch in pool.map(get,jobs):w.writerows(batch)
