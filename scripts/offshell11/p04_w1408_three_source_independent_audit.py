#!/usr/bin/env python3
"""Independent typed three-source W1408 lambda gauge-kernel replay."""
import hashlib
import itertools
import json
from fractions import Fraction
from pathlib import Path
import numpy as np
from p04_aux330_composition_screen import gamma_data,ETA

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031'
SOURCE=BASE/'new_fermion1408_three_source_lambda.json'
OUT=BASE/'new_fermion1408_three_source_independent_audit.json'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def mat(p):
    a=np.zeros((32,32),dtype=np.int64)
    for src,(dst,sign) in enumerate(p):a[dst,src]=sign
    return a
def main():
    target=json.loads(SOURCE.read_text());assert target['passed']
    gp,cp=gamma_data();g=[mat(p) for p in gp];c=mat(cp);eta=np.array(ETA,dtype=np.int64)
    cg=[c@x for x in g]
    def b(a,d,eps):
        if a==d:return np.zeros(32,dtype=np.int64)
        if a>d:return -b(d,a,eps)
        return (c@g[a]@g[d])[:,eps]
    def h(i,a,d,eps):
        out=np.zeros(32,dtype=np.int64);v=0
        if i==v:out+=20*eta[v]*b(a,d,eps)
        if a==v:out-=10*eta[v]*b(d,i,eps)
        if d==v:out-=10*eta[v]*b(i,a,eps)
        if i==a:out-=3*eta[i]*b(v,d,eps)
        if i==d:out+=3*eta[i]*b(v,a,eps)
        return out
    def inc(phi):
        out=np.zeros((11,11,32),dtype=np.int64)
        for a in range(11):
            for d in range(a+1,11):
                out[a,d]=eta[a]*g[a]@phi[d]-eta[d]*g[d]@phi[a]
                out[d,a]=-out[a,d]
        return out
    def proj180(w):
        tau=np.stack([sum(g[a]@w[a,d] for a in range(11)) for d in range(11)])
        spin=sum(g[a]@tau[a] for a in range(11))
        j=np.stack([eta[a]*g[a]@spin for a in range(11)])
        return 180*w-20*inc(tau)+inc(j)
    def lam180(w):
        p=proj180(w)
        def raw(i,a,d):return eta[a]*eta[d]*int(cg[i][0]@p[a,d])
        return 20*raw(0,1,2)-10*raw(1,2,0)-10*raw(2,0,1)
    def build(hook,form,beta):
        sources=[np.zeros((11,11,32),dtype=np.int64) for _ in range(3)]
        for i in range(11):
            spin,sign=np.nonzero((g[i]@g[0])[:,0])[0][0],None
            sign=int((g[i]@g[0])[spin,0])
            for a in range(11):
                for d in range(a+1,11):
                    hv=int(hook[i,a,d][beta]);fv=int(form[i,a,d][beta])
                    if i==0:
                        sources[0][a,d,0]+=eta[a]*eta[d]*hv
                        sources[0][d,a,0]-=eta[a]*eta[d]*hv
                        sources[2][a,d,0]+=eta[a]*eta[d]*fv
                        sources[2][d,a,0]-=eta[a]*eta[d]*fv
                    sources[1][a,d,spin]+=eta[a]*eta[d]*eta[i]*hv*sign
                    sources[1][d,a,spin]-=eta[a]*eta[d]*eta[i]*hv*sign
        return [Fraction(lam180(w),180) for w in sources]
    coeff=[Fraction(1),Fraction(-9,10),Fraction(7)]
    rows={};nonzero=0
    for eps in range(32):
        hook=np.zeros((11,11,11,32),dtype=np.int64)
        form=np.zeros_like(hook)
        for i in range(11):
            for a in range(11):
                for d in range(a+1,11):
                    hook[i,a,d]=h(i,a,d,eps)
                    hook[i,d,a]=-hook[i,a,d]
        for a in range(1,11):
            for d in range(a+1,11):
                value=eta[0]*b(a,d,eps)
                for i,j,k in itertools.permutations((0,a,d)):
                    parity=sum((i,j,k)[x]>(i,j,k)[y] for x in range(3) for y in range(x+1,3))
                    if j<k:form[i,j,k]=(-1 if parity&1 else 1)*value
        for beta in range(32):
            row=build(hook,form,beta)
            assert sum(x*y for x,y in zip(coeff,row))==0
            rows[eps,beta]=row;nonzero+=int(any(row))
    first,second=rows[0,14],rows[16,30]
    assert first==[Fraction(-5360,9),Fraction(-800),Fraction(-160,9)]
    assert second==[Fraction(1040,9),Fraction(800,3),Fraction(160,9)]
    minor=first[0]*second[1]-first[1]*second[0]
    assert minor==Fraction(-1792000,27) and nonzero==32
    pure=np.zeros((11,11,11,32),dtype=np.int64)
    for i,a,d,v in ((0,1,2,2),(1,0,2,1),(2,0,1,-1)):
        pure[i,a,d,0]=v;pure[i,d,a,0]=-v
    physical=build(pure,np.zeros_like(pure),0)
    assert physical==[Fraction(320,9),Fraction(160,3),Fraction(0)]
    value=sum(x*y for x,y in zip(coeff,physical));assert value==Fraction(-112,9)
    report={'schema':'p04-w1408-three-source-independent-audit-v1','passed':True,
            'gauge_cells':len(rows),'nonzero_cells':nonzero,'rank':2,
            'kernel_coefficients':[str(x) for x in coeff],
            'witness_rows':[[str(x) for x in first],[str(x) for x in second]],
            'minor':str(minor),'pure_hook_output':[str(x) for x in physical],
            'pure_hook_kernel_lambda':str(value),'source_sha256':sha(SOURCE),
            'scope':'One fixed charge pair and one quotient separator. Full K_A descent, W gauge graph, full Hom20 and intrinsic quotient map are untested.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(OUT,sha(OUT))
if __name__=='__main__':main()
