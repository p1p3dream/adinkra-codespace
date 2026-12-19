#!/usr/bin/env python3
"""Contract the first unprojected angular moment of the full top residual."""
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import combinations_with_replacement
from math import factorial, prod
import json
import numpy as np

import p05_full32_nonminimal_metric_adjoint_action as R
import p05_full32_nonminimal_metric_five_radical_euler as A

P,I,WORD=R.P,R.I,R.WORD
DIR=A.ROOT/'docs/11d-offshell-work/P05'
DIGEST={
 'global_top_two_seeds':'a5a0c4db53793c66c2825d665a1825a0e089e6e018d22a36f2981199eab1e776',
 'diagonal_residual':'40613ec861c001a3db8a2fd681787f559d78e254d1bc9abb5145333ae34f99f0',
}


def push(out,k,c):
    c=(out[k]+c)%P
    if c: out[k]=c
    elif k in out: del out[k]


def fact(lam):
    return prod(factorial(n) for n in Counter(lam).values())


def bras(G):
    # Coefficients of conjugate Riesz bra, encoded by +i at construction.
    x=Counter()
    for n18 in range(4):
        l=(16,)*(3-n18)+(18,)*n18
        c=pow(I,n18,P)*pow(fact(l),-1,P)
        for j,z in ((16,1),(18,I)):
            k,s=R.monomial(l+(j,)+WORD+(16,),c*z)
            push(x,k,s)
    y=Counter()
    for h in (0,1):
        for j in range(2,11):
            mat=G[h]@G[j]
            cols=np.argmax(abs(mat),axis=1)
            scal=(-I if h==0 else -1)*pow(2,-1,P)%P
            def move(src):
                dst=Counter()
                for k,c in src.items():
                    for i,a in enumerate(k):
                        b=list(k)
                        b[i]=int(cols[a])
                        out,s=R.monomial(b,c*scal*int(mat[a,cols[a]]))
                        if out is not None: push(dst,out,s)
                return dst
            for k,c in move(move(x)).items():
                push(y,k,-c)
    return x,y


def lap(src):
    dst=Counter()
    for (l,w,v),c in src.items():
        for j,n in Counter(l).items():
            if n>=2:
                a=list(l)
                a.remove(j);a.remove(j)
                push(dst,(tuple(a),w,v),c*n*(n-1))
    return dst


def qmul(src):
    dst=Counter()
    for (l,w,v),c in src.items():
        for j in range(16,32):
            push(dst,(tuple(sorted(l+(j,j))),w,v),c)
    return dst


def harmonic_top(b):
    z=Counter()
    for k,c in b.items():
        l,w,v=k[:3],k[3:11],k[11]
        if min(l)<16 or v<16: continue
        for i,j in enumerate(w):
            if j<16: continue
            u=w[:i]+w[i+1:]
            if sum(x<16 for x in u)!=6: continue
            push(z,(tuple(sorted(l+(j,))),u,v),(-1)**i*c)
    ans=z.copy()
    d=lap(z)
    for k,c in qmul(d).items(): push(ans,k,-c*pow(40,-1,P))
    for k,c in qmul(qmul(lap(d))).items(): push(ans,k,c*pow(2880,-1,P))
    assert not lap(ans)
    return ans, len(z)


def kval(C,l,w,v):
    # Coefficients in K partial_v F: signed theta pair removals.
    a=tuple(sorted(l+(v,)))
    for h,i in enumerate(w):
        for j,k in enumerate(w[h+1:],h+1):
            c=int(C[i,k])
            if c:
                u=tuple(x for x in w if x not in (i,k))
                yield (u,a), c*(-1)**(h+j-1)*a.count(v)


def residual_read(C,b):
    test,raw_count=harmonic_top(b)
    requests=Counter()
    for (l,w,v),c in test.items():
        c*=fact(l)
        for i,j in enumerate(w):
            if C[v,j]:
                push(requests,(w[:i]+w[i+1:],l),-c*(-1)**i*int(C[v,j]))
        for j in set(l)-set(w):
            t=tuple(sorted(w+(j,)))
            a=list(l);a.remove(j)
            for key,q in kval(C,tuple(a),t,v):
                push(requests,key, c*(-1)**t.index(j)*q*pow(4,-1,P))
    return requests,(raw_count,len(test),len(requests))


def control_read(C,b):
    requests=Counter()
    for k,c in b.items():
        l,w,v=k[:3],k[3:11],k[11]
        for key,q in kval(C,l,w,v):
            push(requests,key,c*q*fact(l))
    return requests


def evaluator():
    QB=A.load('component_susy_gauge_polynomial_v1',32,(32,231,352),'<i4',b'QGAUGEP1')
    HB=A.load('component_boson_closure_gauge_homotopy_v1',32,(528,66,231),'<i8',b'BOSGAUH1')
    JJ=A.load('component_fermion_closure_euler_homotopy_v1',48+11*352**2*2,
              (528,352,352),'<i2',b'FERMEUH1')
    H2=A.load('component_reducibility_closure_homotopy_v1',64,(528,11,66),'<i4',b'GHSTHOM1')
    H3=A.load('component_reducibility_closure_homotopy_v1',64+528*11*66*4,
              (528,1,11),'<i8',b'GHSTHOM1')
    inds={z:i for i,z in enumerate(combinations_with_replacement(range(32),2))}
    sym=list(combinations_with_replacement(range(11),2))
    base=np.zeros((231,2),dtype=np.int64)
    for j in range(11):
        base[sym.index((j,j)),0]=-1 if j==0 else 1
        base[sym.index((j,j)),1]=4 if j>=2 else 0

    @lru_cache(96)
    def mat(j,t,k):
        if j in (0,2):
            return np.asarray(QB[t].T if j==0 else QB[t],dtype=np.int64)%P
        arr={1:JJ,3:HB,4:H2,5:H3}[j]
        out=np.asarray(arr[inds[tuple(sorted((t,k)))]],dtype=np.int64)
        if j==3: out=out*np.array([3]*11+[4]*55)[:,None]
        return out%P

    @lru_cache(60000)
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
        return out%P

    def apply(req):
        out=np.zeros(2,dtype=np.int64)
        for (w,l),c in sorted(req.items()):
            out=(out+c*pref(w,l)[0,:])%P
        return out.tolist(),pref.cache_info()._asdict()
    return apply


def main():
    rec={}
    for suf,h in DIGEST.items():
        b=(DIR/f'p05_full32_nonminimal_metric_{suf}-20261203.json').read_bytes()
        assert sha256(b).hexdigest()==h
        rec[suf]=json.loads(b)
    for k,h in A.BINDS.items():
        if 'susy_euler_polynomial' not in k:
            assert sha256((A.R/k).read_bytes()).hexdigest()==h
    folder='h_spinor_1760_physical_join_v1'
    fname='device_report.json.basis.bin'
    G=A.load(folder,16392,(11,32,32),'i1',b'H1760MJ1',fname).astype(np.int64)
    C=A.load(folder,16392+11264,(32,32),'i1',b'H1760MJ1',fname).astype(np.int64)
    x,y=bras(G)
    tests,shapes=zip(*(residual_read(C,b) for b in (x,y)))
    ctr=[control_read(C,b) for b in (x,y)]
    assert (len(x),len(y))==(8,1420)
    ev=evaluator()
    controls=[ev(t)[0] for t in ctr]
    assert controls[0]==rec['global_top_two_seeds']['minor'][1]
    # Radial two-frame check on the compact-averaged metric payload:
    # control(s)=2s*trace + (1-11s/18)*transverse,
    # s=sin(theta1)^2+sin(theta2)^2. The full angular second sum has s''=36.
    tr,perp=controls[0]
    radial1=(22*perp-72*tr)%P
    assert controls[1]==[0,radial1]
    moments=[ev(t)[0][1] for t in tests]
    physical=[-z*pow(16,-1,P)%P for z in moments]
    assert physical[0]==5*rec['diagonal_residual']['off_diagonal_residual_with_archived_metric_factor']
    # Six-step physical comparison: Qg_BF and transpose (already unit scale),
    # J9/54, weighted HB/216, H2/2160, H3/23760 after differentiating H.
    # The single Sq minus and four H minuses cancel the exterior super sign.
    denom=prod((54,216,2160,23760,1,3,4,6,8,10))
    finite_scale=pow(denom,-1,P)
    print(json.dumps({
       'schema':'p05-full32-nonminimal-metric-frame-contraction-v1',
       'bound_receipt_sha256':DIGEST,
       'prime':P,'sqrt_minus_one':I,
       'compact_averaged_radial_control_at_s_equals_one':(2*tr+7*pow(18,-1,P)*perp)%P,
       'explicit_control_contractions_by_power_and_seed':controls,
       'residual_restricted_raw_harmonic_and_circuit_request_counts':shapes,
       'whole_residual_contractions_raw':moments,
       'whole_residual_contractions_archived_metric_normalization':physical,
       'finite_comparison_common_denominator':denom,
       'whole_residual_contractions_finite_comparison_normalized':[u*finite_scale%P for u in physical],
       'finite_comparison_control_trace_and_physical_metric_normalized':[
           [row[0]*finite_scale%P,-row[1]*finite_scale*pow(16,-1,P)%P] for row in controls],
       'scope':'Scalar contractions for unprojected angular powers zero and one. Neither one is the allowed-projector G r action or an image/rank certificate.',
    },indent=2))

if __name__=='__main__':
    main()
