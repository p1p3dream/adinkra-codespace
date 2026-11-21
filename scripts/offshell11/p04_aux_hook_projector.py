#!/usr/bin/env python3
"""Integral tracefree-hook projector on V tensor Lambda^k V, k=2..5."""
from __future__ import annotations
import argparse,hashlib,json
from functools import lru_cache
from itertools import combinations
from pathlib import Path
from p04_aux65_composition_screen import gamma_data, form_spinor_pair, ETA
ROOT=Path(__file__).resolve().parents[2]
G,C=gamma_data()

def parity(seq):
    return -1 if sum(seq[i]>seq[j] for i in range(len(seq)) for j in range(i+1,len(seq)))%2 else 1

@lru_cache(maxsize=None)
def B(axes,s):
    if len(set(axes))<len(axes):return None,0
    t,z=form_spinor_pair(C,G,tuple(sorted(axes)),s)
    return t,parity(axes)*z

def T(i,J,v,s):
    if i!=v:return None,0
    t,z=B(tuple(J),s)
    return t,ETA[v]*z

def hook(k,i,J,v,s):
    assert len(J)==k
    d=11;scale=(k+1)*(d-k+1);out={}
    def add(t,z):
        if z:out[t]=out.get(t,0)+z
    t,z=T(i,J,v,s);add(t,(scale-(d-k+1))*z)
    for r,j in enumerate(J):
        Jr=(i,)+tuple(J[:r])+tuple(J[r+1:])
        t,z=T(j,Jr,v,s);add(t,-(d-k+1)*(-1)**(r+1)*z)
        if i==j:
            tr=(v,)+tuple(J[:r])+tuple(J[r+1:])
            t,z=B(tr,s);add(t,-(k+1)*(-1)**r*ETA[i]*z)
    return {a:b for a,b in out.items() if b}

def combine(out,src,sign=1):
    for t,z in src.items():out[t]=out.get(t,0)+sign*z
    return {t:z for t,z in out.items() if z}

def main():
    parser=argparse.ArgumentParser();parser.add_argument('rank',type=int,choices=(2,3,4,5));a=parser.parse_args();k=a.rank
    checks={'alternation':0,'wedge':0,'trace':0};nonzero=None
    for v,s in [(0,0),(6,21)]:
      for i in range(11):
       for J in combinations(range(11),k):
        h=hook(k,i,J,v,s)
        if h and nonzero is None:nonzero=(v,s,i,J,h)
        for r in range(k-1):
            Jp=list(J);Jp[r],Jp[r+1]=Jp[r+1],Jp[r]
            assert h==combine({},hook(k,i,tuple(Jp),v,s),-1)
            checks['alternation']+=1
      for K in combinations(range(11),k+1):
        wedge={}
        for r,j in enumerate(K):wedge=combine(wedge,hook(k,j,K[:r]+K[r+1:],v,s),(-1)**r)
        assert not wedge;checks['wedge']+=1
      for K in combinations(range(11),k-1):
        trace={}
        for i in range(11):trace=combine(trace,hook(k,i,(i,)+K,v,s),ETA[i])
        assert not trace;checks['trace']+=1
    assert nonzero
    out=ROOT/f'results/direct_splitting_p04_aux_hook{k}_20261031/projector_receipt.json';out.parent.mkdir(parents=True,exist_ok=True)
    receipt={'passed':True,'rank':k,'checks':checks,'nonzero_witness':str(nonzero)[:300],
             'integral_scale':(k+1)*(12-k),'source_sha256':hashlib.sha256((ROOT/'scripts/offshell11/p04_aux_hook_projector.py').read_bytes()).hexdigest(),
             'scope':'Young/wedge/trace projector only; no map covariance or P04 composition'}
    out.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n');print(k,checks)
if __name__=='__main__':main()
