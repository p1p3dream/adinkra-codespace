#!/usr/bin/env python3
"""Two global B8 columns on two spectator reads of the same top word."""
from functools import lru_cache
from hashlib import file_digest, sha256
from itertools import combinations_with_replacement
import json
import numpy as np
import p05_full32_nonminimal_metric_five_radical_euler as A

P=A.ROOT/'docs/11d-offshell-work/P05'
PM=65521
I=24297


def main():
    files={
       'global_top_seed':'3fafa24a936896e349f4219bcc41a81ad028ce522985ee0a32adc74433439793',
       'five_radical_euler':'159157d121885f6838ae1d9b97269303da76b8bd76337f44e2c1457461333316',
    }
    archive={}
    for suffix,digest in files.items():
        data=(P/f'p05_full32_nonminimal_metric_{suffix}-20261203.json').read_bytes()
        assert sha256(data).hexdigest()==digest
        archive[suffix]=json.loads(data)
    for name,digest in A.BINDS.items():
        if 'susy_euler_polynomial' in name:
            continue
        with (A.R/name).open('rb') as f:
            assert file_digest(f,'sha256').hexdigest()==digest
    assert I**2%PM==PM-1
    C=A.load('h_spinor_1760_physical_join_v1',16392+11264,(32,32),'i1',b'H1760MJ1',
             'device_report.json.basis.bin').astype(np.int64)
    QB=A.load('component_susy_gauge_polynomial_v1',32,(32,231,352),'<i4',b'QGAUGEP1')
    HB=A.load('component_boson_closure_gauge_homotopy_v1',32,(528,66,231),'<i8',b'BOSGAUH1')
    JJ=A.load('component_fermion_closure_euler_homotopy_v1',48+11*352**2*2,
              (528,352,352),'<i2',b'FERMEUH1')
    H2=A.load('component_reducibility_closure_homotopy_v1',64,(528,11,66),'<i4',b'GHSTHOM1')
    H3=A.load('component_reducibility_closure_homotopy_v1',64+528*11*66*4,
              (528,1,11),'<i8',b'GHSTHOM1')
    pair={z:i for i,z in enumerate(combinations_with_replacement(range(32),2))}
    sym=list(combinations_with_replacement(range(11),2))
    seeds=np.zeros((231,2),dtype=np.int64)
    for j in range(11):
        seeds[sym.index((j,j)),0]=-1 if j==0 else 1
        seeds[sym.index((j,j)),1]=4 if j>=2 else 0

    @lru_cache(None)
    def md(stage,j):
        if stage in (0,2):
            return (QB[j].T if stage==0 else QB[j]).astype(np.int64)%PM, None
        array={1:JJ,3:HB,4:H2,5:H3}[stage]
        d,e=[np.asarray(array[pair[tuple(sorted((j,w)))]],dtype=np.int64) for w in (16,18)]
        if stage==3:
            factors=np.array([3]*11+[4]*55)[:,None]
            d,e=factors*d,factors*e
        return (d+I*e)%PM,d%PM
    @lru_cache(None)
    def alt(word):
        if not word:
            return seeds%PM,np.zeros_like(seeds)
        a=b=0
        for i,j in enumerate(word):
            u,v=alt(word[:i]+word[i+1:])
            M,N=md(len(word)-1,j)
            a=a+(-1)**i*(M@u)
            b=b+(-1)**i*(M@v+(0 if N is None else N@u))
        return a%PM,b%PM

    row_a=archive['global_top_seed']
    top=tuple(row_a['top_word'])
    saved=tuple(archive['five_radical_euler']['theta_six_word'])
    word_new=tuple(j for j in top if j!=1)
    oldtr=tuple(row_a['top_raw_gaussian'])
    tv=archive['five_radical_euler']['coefficient_gaussian_integer_before_common_nonzero_normalizations']
    new_perp=int(alt(word_new)[0][0,1])
    r0=[(oldtr[0]+I*oldtr[1])%PM, (4*(new_perp+I*(tv[0]+I*tv[1])))%PM]
    terms=[]
    r1=np.zeros(2,dtype=np.int64)
    for j,lam in ((16,1),(18,I)):
        augmented=tuple(sorted((j,)+top))
        pos=augmented.index(j)
        for h,u in enumerate(augmented):
            for l in range(h+1,len(augmented)):
                v=augmented[l]
                c=int(C[u,v])
                if not c:
                    continue
                w=tuple(z for z in augmented if z not in (u,v))
                der=alt(w)[1][0,:]
                multiplier=lam*((-1)**(pos+h+l-1))*c
                r1=(r1+multiplier*der)%PM
                terms.append({'contracted':j,'K_pair':[u,v],'word':w,
                              'signed_multiplier':multiplier,'derivatives':der.tolist()})
    determinant=(r0[0]*int(r1[1])-r0[1]*int(r1[0]))%PM
    allowed={(0,0),(1,1),(2,0),(2,2)}
    def c2(a,b):
        return a*(a+9)+b*(b+7)
    good={c2(*z) for z in allowed}
    bad={c2(a,b) for a in range(7) for b in range(a+1) if (a,b) not in allowed}
    assert good == {0,18,22,40} and not (good & bad)
    c2_nodes=sorted(good|bad)
    assert len({x%PM for x in c2_nodes})==len(c2_nodes)
    print(json.dumps({
       'schema':'p05-full32-nonminimal-metric-global-top-two-seeds-v1',
       'bound_receipts_sha256': files,
       'prime':PM,'sqrt_minus_one':I,'top_word':top,
       'top_rows':['v=e16+i e18','v=e16'],
       'primitive_columns':['K partial_{lambda,v} tilde Phi0(eta)',
                           'K partial_{lambda,v} tilde Phi0(raw transverse Euler metric)'],
       'new_transverse_cofactor_residue':new_perp,
       'contraction_terms_second_row':terms,
       'minor':[r0,r1.tolist()],
       'determinant':determinant,
       'compact_invariant_B8_C2_ambient_safe_nodes':c2_nodes,
       'compact_invariant_B8_C2_keep':sorted(good),
       'projector_degree_bound':len(c2_nodes)-1,
       'scope':'Nonzero minor certifies rank at least two of the genuine global B8 top image, not full coverage or prescribed-source membership.',
    },indent=2))
    assert determinant!=0


if __name__=='__main__':
    main()
