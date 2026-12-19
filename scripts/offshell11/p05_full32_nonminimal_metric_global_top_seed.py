#!/usr/bin/env python3
"""Accessible literal top of one global scalar B8 seed."""
from functools import lru_cache
from hashlib import file_digest, sha256
from itertools import combinations_with_replacement
import json
import numpy as np
import p05_full32_nonminimal_metric_five_radical_euler as A

P = A.ROOT / 'docs/11d-offshell-work/P05'


def exact_coefficient(words):
    for name,digest in A.BINDS.items():
        if 'susy_euler_polynomial' in name:
            continue
        with (A.R/name).open('rb') as f:
            assert file_digest(f,'sha256').hexdigest()==digest
    QB=A.load('component_susy_gauge_polynomial_v1',32,(32,231,352),'<i4',b'QGAUGEP1')
    HB=A.load('component_boson_closure_gauge_homotopy_v1',32,(528,66,231),'<i8',b'BOSGAUH1')
    JJ=A.load('component_fermion_closure_euler_homotopy_v1',48+11*352**2*2,
              (528,352,352),'<i2',b'FERMEUH1')
    H2=A.load('component_reducibility_closure_homotopy_v1',64,(528,11,66),'<i4',b'GHSTHOM1')
    H3=A.load('component_reducibility_closure_homotopy_v1',64+528*11*66*4,
              (528,1,11),'<i8',b'GHSTHOM1')
    pair={z:i for i,z in enumerate(combinations_with_replacement(range(32),2))}
    sym=list(combinations_with_replacement(range(11),2))
    eta=np.zeros(231,dtype='O')
    for j in range(11):
        eta[sym.index((j,j))]=-1 if j==0 else 1
    @lru_cache(None)
    def derivative(stage,j):
        if stage in (0,2):
            return (QB[j].T if stage==0 else QB[j]).astype('O'),None
        array={1:JJ,3:HB,4:H2,5:H3}[stage]
        z=[array[pair[tuple(sorted((j,w)))]].astype('O') for w in (16,18)]
        if stage==3:
            weight=np.array([3]*11+[4]*55,dtype='O')[:,None]
            z=[v*weight for v in z]
        return z
    @lru_cache(None)
    def alt(word):
        if not word:
            return eta,np.zeros(231,dtype='O')
        a=b=0
        for i,j in enumerate(word):
            u,v=alt(word[:i]+word[i+1:])
            D,E=derivative(len(word)-1,j)
            r,s=D@u,D@v
            if E is not None:
                r,s=r-E@v,s+E@u
            a=a+(-1)**i*r
            b=b+(-1)**i*s
        return a,b
    out={}
    for w in words:
        a,b = alt(w)
        out[w] = int(a[0]), int(b[0])
    return out


def main():
    path=P/'p05_full32_nonminimal_metric_trace_closure_cut-20261203.json'
    raw=path.read_bytes()
    digest=sha256(raw).hexdigest()
    assert digest=='9c71c022e02853c8260a2acdd0e4c852d86c925d7be5eb9215fb4fcfbe0e00f9'
    rec=json.loads(raw)
    G=A.load('h_spinor_1760_physical_join_v1',16392,(11,32,32),'i1',b'H1760MJ1',
             'device_report.json.basis.bin').astype(np.int64)
    C=A.load('h_spinor_1760_physical_join_v1',16392+11264,(32,32),'i1',b'H1760MJ1',
             'device_report.json.basis.bin').astype(np.int64)
    assert np.array_equal(C.T,-C)
    CG=C@G
    assert not (CG[:,16,16]-CG[:,18,18]).any()
    assert not (CG[:,16,18]+CG[:,18,16]).any()
    assert {int(j):int(C[16,j]) for j in np.flatnonzero(C[16])}=={1:1}
    assert {int(j):int(C[18,j]) for j in np.flatnonzero(C[18])}=={3:1}
    assert not (G[0]-G[1])[:,:16].any()
    saved=tuple(rec['theta_word'])
    probe=tuple(sorted((3,)+saved))
    new=tuple(j for j in probe if j!=1)
    x,y=exact_coefficient([new])[new]
    u,v=rec['trace_gaussian_coefficient_before_common_normalizations']
    assert probe.index(1)%2 == probe.index(3)%2 == 0
    final=(4*(x-v),4*(y+u))
    print(json.dumps({
       'schema':'p05-full32-nonminimal-metric-global-top-seed-v1',
       'trace_receipt_sha256':digest,
       'seed':'K partial_lambda[v] Phi0_lift(eta), K=theta^T C theta/2',
       'spectator_v_and_active_lambda':[[16,1,0],[18,0,1]],
       'q0K_at_probe':['theta1','i theta3'],
       'new_trace_word':new,
       'new_trace_raw_gaussian':[x,y],
       'top_word':probe,
       'top_raw_gaussian':final,
       'scope':'One literal entry of the global compact scalar B8 image, not the target image rank.',
    },indent=2))

if __name__=='__main__':
    main()
