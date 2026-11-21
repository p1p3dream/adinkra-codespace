#!/usr/bin/env python3
"""Independent dense all-gauge-cell rank for two W1408 source channels."""
import hashlib
import json
from fractions import Fraction
from pathlib import Path
import numpy as np

from p04_aux330_composition_screen import gamma_data,ETA

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031'
SOURCE=BASE/'new_fermion1408_two_source_gauge_screen.json'
OUT=BASE/'new_fermion1408_two_source_independent_audit.json'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def mat(perm):
    a=np.zeros((32,32),dtype=np.int64)
    for source,(target,sign) in enumerate(perm):a[target,source]=sign
    return a
def main():
    target=json.loads(SOURCE.read_text());assert target['passed']
    perms,cperm=gamma_data();g=[mat(p) for p in perms];c=mat(cperm);eta=np.array(ETA,dtype=np.int64)
    def bilinear(a,b,eps):
        if a==b:return np.zeros(32,dtype=np.int64)
        if a>b:return -bilinear(b,a,eps)
        return (c@g[a]@g[b])[:,eps]
    def hook(a,b,eps):
        i=v=0;result=20*eta[v]*bilinear(a,b,eps)
        if a==v:result-=10*eta[v]*bilinear(b,i,eps)
        if b==v:result-=10*eta[v]*bilinear(i,a,eps)
        if i==a:result-=3*eta[i]*bilinear(v,b,eps)
        if i==b:result+=3*eta[i]*bilinear(v,a,eps)
        return result
    def inc(phi):
        out=np.zeros((11,11,32),dtype=np.int64)
        for a in range(11):
            for b in range(a+1,11):
                out[a,b]=eta[a]*g[a]@phi[b]-eta[b]*g[b]@phi[a]
                out[b,a]=-out[a,b]
        return out
    def projector180(w):
        tau=np.stack([sum(g[a]@w[a,b] for a in range(11)) for b in range(11)])
        spin=sum(g[a]@tau[a] for a in range(11))
        j=np.stack([eta[a]*g[a]@spin for a in range(11)])
        return 180*w-20*inc(tau)+inc(j)
    cg=[c@g[a] for a in range(11)]
    def return180(w):
        def raw(i,a,b):return int(cg[i][0]@w[a,b])
        return 20*raw(0,1,2)-10*raw(1,2,0)-10*raw(2,0,1)
    rows={};nonzero=0
    for eps in range(32):
        hook_values={(a,b):hook(a,b,eps) for a in range(11) for b in range(a+1,11)}
        form_values={(a,b):eta[0]*bilinear(a,b,eps) for a in range(1,11) for b in range(a+1,11)}
        for beta in range(32):
            vals=[]
            for channel in (hook_values,form_values):
                w=np.zeros((11,11,32),dtype=np.int64)
                for (a,b),v in channel.items():
                    w[a,b,0]=int(v[beta]);w[b,a,0]=-int(v[beta])
                vals.append(Fraction(return180(projector180(w)),180))
            rows[(eps,beta)]=vals
            nonzero+=int(any(vals))
    first=rows[(0,14)];second=rows[(16,30)]
    assert first==[Fraction(-3856,9),Fraction(-128,9)]
    assert second==[Fraction(1264,9),Fraction(128,9)]
    determinant=first[0]*second[1]-first[1]*second[0]
    assert determinant==-4096 and nonzero==32
    report={'schema':'p04-w1408-two-source-independent-audit-v1','passed':True,
            'gauge_cells':len(rows),'nonzero_cells':nonzero,
            'witness_0_14':[str(v) for v in first],
            'witness_16_30':[str(v) for v in second],
            'determinant':str(determinant),'rank':2,
            'source_sha256':sha(SOURCE),
            'scope':'Two natural source channels and one fixed return/target separator only. Full 20D Hom can still cancel.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(OUT,sha(OUT))
if __name__=='__main__':main()
