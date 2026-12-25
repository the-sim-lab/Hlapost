from common import *
import multiprocessing as mp,numpy as np,json,ast
os.environ['HLAPOST_IMPUTE_PARTIAL']='1'
sys.path.insert(0,str(S/'frozen_v11'))
from hlapost_sc import H
C=H.B
C.IMGT_NUC=D/'IMGTHLA/hla_nuc.fasta'
C.FREQ_TSV=D/'info/hla_freq.tsv'
C.NOM_G=D/'IMGTHLA/wmda/hla_nom_g.txt'
C.CAND_FASTA=B/'references/candidates_ABC.fasta'
NOM_G=C.NOM_G
_G=None
defaultdict=collections.defaultdict
for f in ['score_validation24.py','frozen_large/analyze_frozen_large.py']:
 for n in ast.parse((B/'scripts'/f).read_text()).body:
  if isinstance(n,ast.FunctionDef) and n.name in ['two_field','parse_truth','m','g_groups','locus_score_g']:exec(compile(ast.Module(body=[n],type_ignores=[]),f,'exec'))
match2=m
truths={}
for ds,_,_,fn in sets:
 for row in list(csv.reader(open(S/'truth/test'/fn),delimiter='\t'))[1:]:
  if len(row)>=4:truths[ds,row[0]]=row[1:4]
def run(key):
 ds,s,i,c=key
 p=S/'results'/s/'reads'/(c+'.fq.gz')
 pats,reads,n,_=H.collect_evidence_keep(str(p),'-none-',ref)
 tool='hlapost_f11' if ds in ('GSE120221','GSE324622') else 'hlapost_imp'
 archive=json.loads((S/'results'/s/'runs'/c/tool/'result.json').read_text())
 extra={l:[a for a,v in obj['added']] for l,obj in archive['expansion'].items() if obj['added']}
 ex=H.extend_reference(ref,rare,extra) if extra else ref
 out=[]
 for j,l in enumerate('ABC'):
  rr=ref
  if l in extra:
   rr=ex
   M=np.vstack([rare[l]['ref'][rare[l]['names'].index(a)] for a in extra[l]])
   acc=defaultdict(int)
   for cnt,pat,al,mm in reads[l].values():
    d=H.mm_at(M,al);acc[pat+np.where(d<=mm,d,-1).astype(np.int8).tobytes()]+=cnt
   pats[l]=acc
  row=list(key)+[l,n]
  for use in [True,False]:
   res=C.genotype_locus(l,pats[l],rr,use_prior=use)
   call=res['call'] if res else []
   row+=[' + '.join(sorted(call)) or 'NO_CALL',locus_score_g(call,parse_truth(truths[ds,i][j])) or 0,res['posterior'] if res else '']
  old=jobs[key][l]
  row+=[int(row[6]==' + '.join(sorted(old['call'].split(' + '))) and row[7]==int(old['score_g']) and n==int(old['hla_reads']))]
  oldpost=archive[l]['posterior'] if archive[l] else ''
  row.extend([oldpost,abs(float(row[8] or 0)-float(oldpost or 0)),','.join(extra.get(l,[]))])
  out.append(row)
 return out
jobs=defaultdict(dict)
for ds,r in sc():
 if r['tool']=='hlapost':jobs[ds,r['sample'],r['individual'],r['condition']][r['locus']]=r
print(len(jobs),[k for k in jobs if (k[0],k[2]) not in truths][:3],flush=True)
ref=C.build_reference();rare=H.build_rare(ref)
f=Path('raw/fixed.tsv')
done=collections.Counter(tuple(list(r.values())[:4]) for r in rows(f)) if f.exists() else {}
with f.open('a') as h,mp.get_context('fork').Pool(4) as pool:
 w=csv.writer(h,delimiter='\t')
 if not done:w.writerow('dataset sample donor condition locus reads freq score posterior flat score_flat posterior_flat reproduced original_posterior abs_diff added'.split())
 for batch in pool.imap_unordered(run,sorted([k for k in jobs if done.get(k)!=3],key=lambda k:(k[1]!='TRI_NA19908',k[3],k[0]))):
  w.writerows(batch);h.flush()
