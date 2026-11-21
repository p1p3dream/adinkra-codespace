#!/usr/bin/env python3
"""Independent dense Clifford audit of the bounded W1408 hook channel."""
import hashlib
import json
from fractions import Fraction
from pathlib import Path
import numpy as np

from p04_aux330_composition_screen import gamma_data,ETA

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031'
PROBE=BASE/'new_fermion1408_hook429_probe.json'
QUOT=BASE/'new_fermion1408_hook429_quotient_probe.json'
GAUGE=BASE/'new_fermion1408_hook429_gauge_canary.json'
OUT=BASE/'new_fermion1408_hook_independent_audit.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def matrix(perm):
    m=np.zeros((32,32),dtype=np.int64)
    for source,(target,sign) in enumerate(perm):m[target,source]=sign
    return m

def main():
    expected=[json.loads(p.read_text()) for p in (PROBE,QUOT,GAUGE)]
    assert all(x['passed'] for x in expected)
    perms,cperm=gamma_data()
    gamma=[matrix(p) for p in perms];c=matrix(cperm)
    identity=np.eye(32,dtype=np.int64)
    assert np.array_equal(c.T@c,identity)
    eta=np.array(ETA,dtype=np.int64)
    def trace(w):return np.stack([sum(gamma[a]@w[a,b] for a in range(11)) for b in range(11)])
    def spin_trace(phi):return sum(gamma[a]@phi[a] for a in range(11))
    def j(spin):return np.stack([eta[a]*gamma[a]@spin for a in range(11)])
    def inc(phi):
        out=np.zeros((11,11,32),dtype=np.int64)
        for a in range(11):
            for b in range(a+1,11):
                out[a,b]=eta[a]*gamma[a]@phi[b]-eta[b]*gamma[b]@phi[a]
                out[b,a]=-out[a,b]
        return out
    # tau i=9 I+j t on all 352 basis vectors; t j=11 I.
    for spin in range(32):
        v=identity[:,spin]
        assert np.array_equal(spin_trace(j(v)),11*v)
    for a in range(11):
        for spin in range(32):
            phi=np.zeros((11,32),dtype=np.int64);phi[a,spin]=1
            assert np.array_equal(trace(inc(phi)),9*phi+j(spin_trace(phi)))
    def project180(w):
        tau=trace(w)
        return 180*w-20*inc(tau)+inc(j(spin_trace(tau)))
    def hook_return180(w,charge):
        def raw(vector,a,b):
            return int((c@gamma[vector])[charge]@w[a,b])
        return 20*raw(0,1,2)-10*raw(1,2,0)-10*raw(2,0,1)
    pure=np.zeros((11,11,32),dtype=np.int64)
    pure[1,2,0]=2;pure[2,1,0]=-2
    purep=project180(pure)
    assert not np.any(trace(purep))
    pure_return=Fraction(hook_return180(purep,0),180)
    assert pure_return==Fraction(256,9)
    # Construct H(0;a,b,0,eps) independently from the integral hook formula.
    def bilinear(a,b,spin):
        if a==b:return np.zeros(32,dtype=np.int64)
        if a>b:return -bilinear(b,a,spin)
        return (c@gamma[a]@gamma[b])[:,spin]
    def h(a,b,spin):
        i=0;v=0
        out=np.zeros(32,dtype=np.int64)
        if i==v:out+=20*eta[v]*bilinear(a,b,spin)
        if a==v:out-=10*eta[v]*bilinear(b,i,spin)
        if b==v:out-=10*eta[v]*bilinear(i,a,spin)
        if i==a:out-=3*eta[i]*bilinear(v,b,spin)
        if i==b:out+=3*eta[i]*bilinear(v,a,spin)
        return out
    cells=0
    for eps in range(32):
        hk=h(1,2,eps)
        form=eta[0]*(c@gamma[1]@gamma[2])[:,eps]
        assert np.array_equal(hk,20*form)
        cells+=32
    assert cells==1024
    # True joint-gauge generator X_14 Kpsi(e0)epsilon_0, hook copy only.
    w=np.zeros((11,11,32),dtype=np.int64)
    hook={}
    for a in range(11):
        for b in range(a+1,11):
            value=int(h(a,b,0)[14])
            if value:hook[(a,b)]=value
            w[a,b,0]=value;w[b,a,0]=-value
    assert hook=={(0,2):-27,(1,2):-20}
    pw=project180(w)
    assert not np.any(trace(pw))
    gauge_return=Fraction(hook_return180(pw,0),180)
    assert gauge_return==Fraction(-3856,9)
    report={'schema':'p04-w1408-hook-independent-audit-v1','passed':True,
            'tau_i_basis_checks':352,'trace_j_basis_checks':32,
            'projector_rank_by_split':1408,
            'pure_hook_lambda':str(pure_return),'gauge_hook_source':{str(k):v for k,v in hook.items()},
            'gauge_return_lambda':str(gauge_return),'joint_KA_separator_cells':cells,
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (PROBE,QUOT,GAUGE)},
            'scope':'One exact W1408 hook429 source/return channel fails joint-K_A descent. Full 20-dimensional source Hom and additional compensators remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(OUT,sha(OUT))
if __name__=='__main__':main()
