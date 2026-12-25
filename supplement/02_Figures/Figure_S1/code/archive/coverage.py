from common import *
import re,subprocess as sp,gzip,tarfile,json
from collections import Counter,defaultdict
def panel():
 freq={r['allele']:sum(map(float,list(r.values())[1:6]))/5 for r in rows(D/'info/hla_freq.tsv')}
 best={}
 for rec in (D/'IMGTHLA/hla.dat').read_text().split('\n//'):
  m=re.search(r'^DE   HLA-([ABCEFG]\*[^, ]+)',rec,re.M)
  if not m:continue
  a=m[1];k=':'.join(a.split(':')[:2])
  if a[-1].isalpha() or (a[0] in 'ABC' and k not in freq):continue
  ex=re.findall(r'^FT   (exon|UTR) +(\d+)\.\.(\d+)\s*(?:FT +/number="(\d+)")?',rec,re.M)
  if len(ex)<8 or ex[0][0]!='UTR' or ex[-1][0]!='UTR' or [x[3] for x in ex[1:-1]]!=list(map(str,range(1,len(ex)-1))):continue
  seq=''.join(re.findall('[acgt]+',rec.split('\nSQ   ')[-1].split('\n',1)[-1].lower())).upper()
  if len(seq)!=int(ex[-1][2]):continue
  parts=[seq[int(i)-1:int(j)] for _,i,j,_ in ex]
  if list(map(len,parts[2:4]))!=[270,276] or min(len(parts[0]),len(parts[-1]))<100:continue
  if k not in best:best[k]=(a,parts)
 out={}
 with open('raw/panel.fa','w') as h:
  for l in 'ABCEFG':
   keys=sorted([k for k in best if k[0]==l],key=lambda k:-freq.get(k,0))[:12 if l in 'ABC' else 2]
   print(l,len(keys))
   if l in 'ABC':assert len(keys)==12
   for k in keys:
    a,parts=best[k];print('>'+a,''.join(parts),sep='\n',file=h)
    out[a]=dict(zip(['U5']+['E'+str(i) for i in range(1,len(parts)-1)]+['U3'],map(len,parts)))
 json.dump(out,open('raw/panel.json','w'),indent=1)
 sp.run(['bwa','index','raw/panel.fa'],check=True)
def prepare():
 allowed=defaultdict(dict)
 for ds,r in sc():
  if r['condition']=='all_umi':allowed[ds][r['sample']]=int(r['hla_reads'])
 for ds in ['GSE120221','GSE205796','GSE324622','Minervina','GEUVADIS','MAGE']:
  bulk=ds in ['MAGE','GEUVADIS'];mode='subsampled' if bulk else 'full'
  path=Path('/data/archive/HLApost_processed_reads_release')/(ds+'_'+mode+'.tar')
  counts=Counter()
  with tarfile.open(path) as t, gzip.open('raw/'+ds+'.fq.gz','wb',compresslevel=1) as out:
   for m in t:
    if not m.isfile() or not m.name.endswith('.gz'):continue
    s,name=Path(m.name).parts[-2:]
    if bulk and not re.fullmatch('n1000_s1_R[12].fq.gz',name):continue
    if not bulk and (s not in allowed[ds] or name!='all_umi.fq.gz'):continue
    f=gzip.GzipFile(fileobj=t.extractfile(m))
    for _ in f:
     seq=f.readline();f.readline();q=f.readline();counts[s]+=1
     out.write(('@'+s+'|'+str(counts[s])+'\n').encode()+seq+b'+\n'+q)
  print(ds,len(counts),sum(counts.values()),flush=True)
  if bulk:assert len(counts)==dict(MAGE=196,GEUVADIS=267)[ds] and set(counts.values())=={2000}
  else:assert counts==allowed[ds]
def align(ds):
 ref=json.load(open('raw/panel.json'));ranges={}
 for a,parts in ref.items():
  start=0;ranges[a]=[]
  for e,n in parts.items():ranges[a].append((e,start,start+n));start+=n
 stats=defaultdict(Counter)
 with open('raw/'+ds+'.bwa.log','w') as log:
  p=sp.Popen(['bwa','mem','-t','2','raw/panel.fa','raw/'+ds+'.fq.gz'],stdout=sp.PIPE,stderr=log)
  for line in p.stdout:
   if line.startswith(b'@'):continue
   f=line.decode().split('\t');flag=int(f[1])
   if flag&2304:continue
   s=f[0].split('|')[0];a=f[2];stats[s,'ALL']['input']+=1
   if flag&4 or a[0] not in 'ABC':continue
   pos=int(f[3])-1;hit=Counter()
   for n,op in re.findall(r'(\d+)([A-Z=])',f[5]):
    n=int(n)
    if op in 'M=X':
     for e,b,t in ranges[a]:
      if b>=pos+n:break
      if t>pos:hit[e]+=min(t,pos+n)-max(b,pos)
    if op in 'M=XDN':pos+=n
   for l in ['ALL',a[0]]:
    v=stats[s,l];v['mapped']+=1
    if sum(n for e,n in hit.items() if e.startswith('E')):v['cds']+=1
    n23=hit['E2']+hit['E3'];v['hit23']+=int(n23>0);v['hit20']+=int(n23>=20)
    for e,n in hit.items():
     v[e]+=n;v['depth_'+e]+=n/ref[a][e];v['overlap_'+e]+=1
  assert p.wait()==0
 keys=sorted(set.union(*(set(v) for v in stats.values())))
 with open('raw/'+ds+'.coverage.tsv','w') as h:
  w=csv.writer(h,delimiter='\t');w.writerow(['dataset','sample','locus']+keys)
  for (s,l),v in stats.items():w.writerow([ds,s,l]+[v[k] for k in keys])
 print('aligned',ds,len(stats))
if __name__=='__main__':
 for task in sys.argv[1:]:
  if task=='panel':panel()
  elif task=='prepare':prepare()
  else:align(task)
