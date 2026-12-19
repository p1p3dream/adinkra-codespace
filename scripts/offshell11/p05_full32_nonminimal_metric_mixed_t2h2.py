#!/usr/bin/env python3
"""Contract the full metric residual's t^2 h^2 two-plane numerator coefficient."""
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
import json
import numpy as np

import p05_full32_nonminimal_metric_adjoint_action as R
import p05_full32_nonminimal_metric_frame_contraction as F
import p05_full32_nonminimal_metric_single_plane as S
import p05_full32_nonminimal_metric_five_radical_euler as A

P,I=F.P,F.I
DIR=F.DIR
BIND={
 'p05_full32_nonminimal_metric_single_plane-20261203.json':
  '3aee6807fd0c364389306b290361228371a225501f4135154579a0d05e3884b6',
 'p05_full32_nonminimal_metric_frame_contraction-20261203.json':
  '9e3c49b94747d8c6c1362dc553e5705b0b022c0216ee62f637d724eff2ffce04',
}


def average(G):
    A0=[G[0]@G[j] for j in range(2,11)]
    B0=[G[1]@G[j] for j in range(2,11)]
    assert all(np.array_equal(a@b,b@a) for i,a in enumerate(A0)
               for j,b in enumerate(B0) if i!=j)
    def moves(gs):
        r=[]
        for g in gs:
            q=np.argmax(abs(g),axis=1)
            assert (np.count_nonzero(g,axis=1)==1).all()
            assert not g[:16,:16].any() and not g[16:,16:].any()
            r.append([(int(a),int(g[i,a])) for i,a in enumerate(q)])
        return r
    ma,mb=moves(A0),moves(B0)
    pairs=[(i,j) for i in range(12) for j in range(i+1,12)]
    out=Counter()
    parts=Counter()
    scale=-pow(792,-1,P) # i^2 in the two Wick-time generators.
    # The coefficients -1 for the crossed contractions and 10 for the
    # separated contraction already include all ordered-frame moments.
    axes=[(a,a,b,b,10) for a,b in product(range(9),repeat=2)]
    axes += [(a,b,a,b,-1) for a,b in product(range(9),repeat=2)]
    axes += [(a,b,b,a,-1) for a,b in product(range(9),repeat=2)]
    for first,cre in S.initial().items():
        good=[]
        for ia,ib in product(pairs, repeat=2):
            toggled=set(ia)^set(ib)
            if any(j<3 or j==11 for j in toggled):
                continue
            if 2*sum(first[j]<16 for j in toggled)!=len(toggled):
                continue
            good.append((ia,ib))
            parts[len(set(ia)&set(ib))]+=1
        for (i,j),(k,l) in good:
            for a,b,c,d,w in axes:
                x=list(first)
                x[i],ra=ma[a][x[i]]
                x[j],rb=ma[b][x[j]]
                x[k],rc=mb[c][x[k]]
                x[l],rd=mb[d][x[l]]
                y,co=R.monomial(x,cre*scale*w*ra*rb*rc*rd)
                if y is not None: F.push(out,y,co)
    return out, parts


def fast_metric(req):
    # All signed multiply-adds are exact in binary64: integer entries,
    # and a checked worst-case absolute sum smaller than 2**53.
    QB=A.load('component_susy_gauge_polynomial_v1',32,(32,231,352),'<i4',b'QGAUGEP1')
    HB=A.load('component_boson_closure_gauge_homotopy_v1',32,(528,66,231),'<i8',b'BOSGAUH1')
    JJ=A.load('component_fermion_closure_euler_homotopy_v1',48+11*352**2*2,
              (528,352,352),'<i2',b'FERMEUH1')
    H2=A.load('component_reducibility_closure_homotopy_v1',64,(528,11,66),'<i4',b'GHSTHOM1')
    H3=A.load('component_reducibility_closure_homotopy_v1',64+528*11*66*4,
              (528,1,11),'<i8',b'GHSTHOM1')
    inds={z:i for i,z in enumerate(combinations_with_replacement(range(32),2))}
    sym=list(combinations_with_replacement(range(11),2))
    base=np.zeros(231,dtype=np.float64)
    for j in range(2,11): base[sym.index((j,j))]=4

    @lru_cache(128)
    def mat(j,t,k):
        if j in (0,2):
            M=np.asarray(QB[t].T if j==0 else QB[t],dtype=np.float64)
        else:
            arr={1:JJ,3:HB,4:H2,5:H3}[j]
            M=np.asarray(arr[inds[tuple(sorted((t,k)))]],dtype=np.float64)
            if j==3: M=M*np.array([3]*11+[4]*55)[:,None]
        assert np.max(np.abs(M))*352*24*(P-1)<2**53
        return M

    @lru_cache(180000)
    def pref(word,lam):
        if not word:
            assert not lam
            return base
        j=len(word)-1
        assert len(lam)==(0,1,1,2,3,4)[j]
        out=0
        for i,t in enumerate(word):
            w=word[:i]+word[i+1:]
            if j in (0,2):
                out=out+(-1)**i*(mat(j,t,-1)@pref(w,lam))
            else:
                for k in sorted(set(lam)):
                    a=list(lam);a.remove(k)
                    out=out+(-1)**i*(mat(j,t,k)@pref(w,tuple(a)))
        return np.remainder(out,P)

    order=sorted(req)
    sample=[order[i*(len(order)-1)//11] for i in range(12)]
    slow=F.evaluator()
    for w,l in sample:
        ref=slow({(w,l):1})[0][1]
        assert pref(w,l)[0]==ref
    result=sum(int(pref(w,l)[0])*req[w,l] for w,l in order)%P
    return result,pref.cache_info()._asdict(),len(sample)


def main():
    rec={}
    for f,h in BIND.items():
        b=(DIR/f).read_bytes()
        assert sha256(b).hexdigest()==h
        rec[f]=json.loads(b)
    single,frame=rec.values()
    for k,h in A.BINDS.items():
        if 'susy_euler_polynomial' not in k:
            assert sha256((A.R/k).read_bytes()).hexdigest()==h
    folder='h_spinor_1760_physical_join_v1'
    fname='device_report.json.basis.bin'
    G=A.load(folder,16392,(11,32,32),'i1',b'H1760MJ1',fname).astype(np.int64)
    C=A.load(folder,16392+11264,(32,32),'i1',b'H1760MJ1',fname).astype(np.int64)
    assert sum(Q for Q in (10*9,-1,-1))==8*11
    bra,parts=average(G)
    requests,stats=F.residual_read(C,bra)
    raw,cache,verified=fast_metric(requests)
    scale=-pow(16*frame['finite_comparison_common_denominator'],-1,P)
    n22=raw*scale%P
    m0,m2,m4=single['physical_polynomial_coefficients_zero_two_four']
    f22=(n22-12*m2+36*m0)%P
    print(json.dumps({
       'schema':'p05-full32-nonminimal-metric-mixed-t2h2-v1',
       'bound_receipt_sha256':BIND,'prime':P,
       'bra_patterns_by_number_of_double_slots':dict(sorted(parts.items())),
       'average_bra_nonzero_terms':len(bra),
       'raw_top_harmonic_request_counts':stats,
       'exact_integer_cofactor_crosschecks':verified,
       'cofactor_cache_stats':cache,
       'raw_numerator_t2h2':raw,
       'finite_comparison_numerator_t2h2':n22,
       'finite_comparison_overlap_series_t2h2':f22,
       'scope':'Mixed t^2 h^2 coefficient of the entire H-averaged residual, not a finite two-plane node or projected scalar.',
    },indent=2))


if __name__=='__main__':
    main()
