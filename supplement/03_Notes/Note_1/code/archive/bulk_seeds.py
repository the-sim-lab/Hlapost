from blind import *
import multiprocessing as mp
def test(a):
    os.chdir(w)
    os.environ['HLAPOST_REFERENCE_DIR']=str(w/'hlapost/references')
    sys.path.insert(0,str(w/'hlapost'))
    import hlapost as h
    R=h.core.build_common_allele_index()
    rare=h.build_rare_allele_catalog(R)
    h.core.build_common_allele_index=lambda:R
    h.build_rare_allele_catalog=lambda ref:rare
    r1=a+'1.fq.gz';r2=a+'2.fq.gz'
    cache=h.collect_paired_read_evidence(r1,r2,R)
    h.collect_paired_read_evidence=lambda *args:cache
    orig=json.load(open(a+'.json'))
    real=h.rank_rare_alleles
    with open(base/'evidence'/('seed_bulk_'+a+'.tsv'),'w') as f:
        print('alias','locus','seed','distinct','ranked','call','posterior','same_call','same_added_set',sep='\t',file=f)
        for sd in [0,1,2,42]:
            h.rank_rare_alleles=lambda *args:real(*args,seed=sd)
            sys.argv=['hlapost.py','--r1',r1,'--r2',r2,'--out',a+'_seed'+str(sd)+'.json']
            h.main()
            d=json.load(open(sys.argv[-1]))
            for l in 'ABC':
                names=lambda obj:sorted(z[0] for z in obj['expansion'][l]['added'])
                if sd==0:assert d[l]==orig[l] and names(d)==names(orig)
                print(a,l,sd,len(cache[1][l]),d['expansion'][l]['scored_pairs'],'/'.join(d[l]['call']),d[l]['posterior'],int(d[l]['call']==orig[l]['call']),int(names(d)==names(orig)),sep='\t',file=f,flush=True)
if __name__=='__main__':
    with mp.get_context('spawn').Pool(2) as pool:pool.map(test,['F00','F01'])
