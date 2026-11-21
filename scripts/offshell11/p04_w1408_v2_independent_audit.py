#!/usr/bin/env python3
"""Independent typed W1408 metric bridge, return, and two-source gate."""
import hashlib
import itertools
import json
from fractions import Fraction
from pathlib import Path
import numpy as np

from p04_aux330_composition_screen import gamma_data,ETA

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031'
FILES=[BASE/x for x in ('new_fermion1408_hook429_probe_v2.json',
                       'new_fermion1408_return_variance_v2.json',
                       'new_fermion1408_hook429_gauge_canary_v2.json',
                       'new_fermion1408_two_source_gauge_screen_v2.json')]
OUT=BASE/'new_fermion1408_v2_independent_audit.json'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def matrix(p):
    m=np.zeros((32,32),dtype=np.int64)
    for src,(dst,sign) in enumerate(p):m[dst,src]=sign
    return m
def main():
    reports=[json.loads(p.read_text()) for p in FILES]
    assert all(x['passed'] for x in reports)
    permutations,cp=gamma_data();g=[matrix(p) for p in permutations];c=matrix(cp)
    eta=np.array(ETA,dtype=np.int64);diag=np.diag(eta)
    cg=[c@x for x in g]
    def lvec(a,b,dual):
        m=np.zeros((11,11),dtype=np.int64)
        m[b,a]=-2*(eta[b] if dual else eta[a])
        m[a,b]=2*(eta[a] if dual else eta[b])
        return m
    # Raising the dual two-form slots is a true Lorentz intertwiner.
    for a,b in itertools.combinations(range(11),2):
        assert np.array_equal(diag@lvec(a,b,True),lvec(a,b,False)@diag)
    def return_raw(w,beta,bridge):
        # Tensor indices i,a,b are all dual after the bridge.
        out=np.zeros((11,11,11),dtype=np.int64)
        for i in range(11):
            for a in range(11):
                for b in range(11):
                    out[i,a,b]=int(cg[i][beta]@w[a,b])*(eta[a]*eta[b] if bridge else 1)
        return out
    def act_w(w,lv,s):
        return (np.einsum('ai,ibs->abs',lv,w)+np.einsum('bi,ais->abs',lv,w)
                +np.einsum('st,abt->abs',s,w))
    def act_dual(t,ld):
        return (np.einsum('ij,jab->iab',ld,t)+np.einsum('aj,ijb->iab',ld,t)
                +np.einsum('bj,iaj->iab',ld,t))
    samples=[(0,0,2,0),(17,1,2,0),(3,2,4,17)]
    checks=0;mutation=False
    for a,b in itertools.combinations(range(11),2):
        lv=lvec(a,b,False);ld=lvec(a,b,True);spin=g[a]@g[b]
        for beta,u,v,s in samples:
            w=np.zeros((11,11,32),dtype=np.int64);w[u,v,s]=1;w[v,u,s]=-1
            lhs=act_dual(return_raw(w,beta,True),ld)
            rhs=sum(int(spin[t,beta])*return_raw(w,t,True) for t in range(32) if spin[t,beta])
            rhs+=return_raw(act_w(w,lv,spin),beta,True)
            assert np.array_equal(lhs,rhs)
            checks+=1
            if (a,b,beta,u,v,s)==(0,1,0,0,2,0):
                wrong=act_dual(return_raw(w,beta,False),ld)
                wrong_rhs=sum(int(spin[t,beta])*return_raw(w,t,False) for t in range(32) if spin[t,beta])
                wrong_rhs+=return_raw(act_w(w,lv,spin),beta,False)
                mutation=not np.array_equal(wrong,wrong_rhs)
    assert checks==165 and mutation
    def bilinear(a,b,eps):
        if a==b:return np.zeros(32,dtype=np.int64)
        if a>b:return -bilinear(b,a,eps)
        return (c@g[a]@g[b])[:,eps]
    def hook(a,b,eps):
        i=v=0;out=20*eta[v]*bilinear(a,b,eps)
        if a==v:out-=10*eta[v]*bilinear(b,i,eps)
        if b==v:out-=10*eta[v]*bilinear(i,a,eps)
        if i==a:out-=3*eta[i]*bilinear(v,b,eps)
        if i==b:out+=3*eta[i]*bilinear(v,a,eps)
        return out
    def inc(phi):
        out=np.zeros((11,11,32),dtype=np.int64)
        for a in range(11):
            for b in range(a+1,11):
                out[a,b]=eta[a]*g[a]@phi[b]-eta[b]*g[b]@phi[a]
                out[b,a]=-out[a,b]
        return out
    def project180(w):
        tau=np.stack([sum(g[a]@w[a,b] for a in range(11)) for b in range(11)])
        spin=sum(g[a]@tau[a] for a in range(11))
        j=np.stack([eta[a]*g[a]@spin for a in range(11)])
        return 180*w-20*inc(tau)+inc(j)
    def hook_return180(w):
        t=return_raw(w,0,True)
        return 20*int(t[0,1,2])-10*int(t[1,2,0])-10*int(t[2,0,1])
    pure=np.zeros((11,11,32),dtype=np.int64);pure[1,2,0]=2;pure[2,1,0]=-2
    pure_value=Fraction(hook_return180(project180(pure)),180)
    assert pure_value==Fraction(320,9)
    rows={};nonzero=0
    for eps in range(32):
        h={(a,b):hook(a,b,eps) for a in range(11) for b in range(a+1,11)}
        f={(a,b):eta[0]*bilinear(a,b,eps) for a in range(1,11) for b in range(a+1,11)}
        for beta in range(32):
            row=[]
            for source in (h,f):
                w=np.zeros((11,11,32),dtype=np.int64)
                for (a,b),vec in source.items():
                    value=eta[a]*eta[b]*int(vec[beta])
                    w[a,b,0]=value;w[b,a,0]=-value
                row.append(Fraction(hook_return180(project180(w)),180))
            rows[eps,beta]=row;nonzero+=int(any(row))
    first=rows[0,14];second=rows[16,30]
    assert first==[Fraction(-5360,9),Fraction(-160,9)]
    assert second==[Fraction(1040,9),Fraction(160,9)]
    determinant=first[0]*second[1]-first[1]*second[0]
    assert determinant==Fraction(-25600,3) and nonzero==32
    report={'schema':'p04-w1408-v2-independent-audit-v1','passed':True,
            'metric_bridge_55_generators':True,'return_Lie_checks':checks,
            'missing_metric_J01_mutation':mutation,
            'pure_hook_return':str(pure_value),
            'gauge_rows_checked':len(rows),'nonzero_rows':nonzero,
            'gauge_witnesses':[[str(x) for x in first],[str(x) for x in second]],
            'two_source_determinant':str(determinant),
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in FILES},
            'scope':'Typed W1408 projector bridge and two-source necessary gauge rank only. Full 20D source Hom, full K_A descent and off-shell closure remain open. Prior unbridged 256/9 and -3856/9 operator claims superseded.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(OUT,sha(OUT))
if __name__=='__main__':main()
