#!/usr/bin/env python3
"""Exact scalar and three-form Clifford witnesses after releasing S0."""
import argparse
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
from fractions import Fraction
from hashlib import sha256

import numpy as np

from stage_selected_shell_right_presentation import choices,masks,sg,N,D
from stage_frozen_Maxwell_top_intertwiners import gamma_matrices


def exact_kernel(x):
    # Only a handful of columns. Stop collecting independent rows once
    # the full column dimension is reached.
    rows={}
    for z in x:
        t={j:Fraction(int(v)) for j,v in enumerate(z) if v}
        for p,r in sorted(rows.items()):
            a=t.get(p,0)
            if a:
                for j,b in r.items():
                    t[j]=t.get(j,0)-a*b
                    if not t[j]:del t[j]
        if not t:continue
        p=min(t);a=t[p]
        rows[p]={j:b/a for j,b in t.items()}
        if len(rows)==x.shape[1]:return []
    out=[]
    for j in range(x.shape[1]):
        if j in rows: continue
        z=[Fraction(0)]*x.shape[1]
        z[j]=Fraction(1)
        for p,r in sorted(rows.items(),reverse=True):
            z[p]=-sum(b*z[h] for h,b in r.items() if h!=p)
        out.append(z)
    return out


def wedge_sign(a,b):
    return (-1)**sum((b&((1<<j)-1)).bit_count() for j in masks(a))


def build(fixture,out):
    r=json.loads(fixture.read_text())
    G=gamma_matrices(r).real.astype(np.int64)
    C=np.zeros((D,D),dtype=np.int64)
    for a,(b,c) in enumerate(r['C_inverse_columns']):C[b,a]=-c
    assert np.array_equal(C.T,-C) and np.array_equal(C@C.T,np.eye(D,dtype=np.int64))
    eta=np.array([-1]+[1]*10)
    E=G*eta[:,None,None]
    forms4=choices(4); forms3=choices(3)
    i4={a:j for j,a in enumerate(forms4)}
    i3={a:j for j,a in enumerate(forms3)}
    allv=(1<<11)-1
    def cg(b):
        h=np.eye(D,dtype=np.int64)
        for a in masks(b):h=h@E[a]
        return h@C.T
    def sg_eta(b):return -1 if b&1 else 1
    def WT(y):
        z=np.zeros((len(i3),32,32),dtype=np.int64)
        for j,b in enumerate(forms4):
            for a in masks(b): z[i3[b^(1<<a)]]+=sg(b,a)*(E[a]@y[j])
        q=np.zeros_like(y)
        for j,b in enumerate(forms3):
            for a in range(N):
                if b>>a&1:continue
                q[i4[b|(1<<a)]]+=sg(b,a)*eta[a]*(E[a]@z[j])
        return q
    def blocks():
        u=np.zeros((len(i4),32,32),dtype=np.int64)
        for b in forms4:u[i4[b]]=sg_eta(b)*cg(b)
        A=2|4|8
        g=np.zeros_like(u);h=np.zeros_like(u);f=np.zeros_like(u)
        for a in range(N):
            if A>>a&1:continue
            g[i4[A|(1<<a)]]+=sg(A,a)*eta[a]*cg(1<<a)
        for b in forms3:
            for a in masks(A&b):
                ea=1<<a; d=A^ea; e=b^ea
                if d&e:continue
                h[i4[d|e]]+=sg_eta(b)*eta[a]*sg(A,a)*sg(b,a)*wedge_sign(d,e)*cg(b)
        for b in forms4:
            if b&A:continue
            j=A|b;k=allv^j
            f[i4[k]]+=sg_eta(b)*sg_eta(j)*wedge_sign(j,k)*wedge_sign(A,b)*cg(b)
        return u,(g,h,f)
    S,V=blocks()
    assert np.array_equal(S,-S.transpose(0,2,1)) and np.array_equal(WT(S),32*S)
    assert np.array_equal(V[0],V[0].transpose(0,2,1))
    assert all(np.array_equal(M,-M.transpose(0,2,1)) for M in V[1:])
    def residual(X):
        Y=WT(X)-12*X
        return WT(Y)-32*Y
    # These are the only weights of the first spinor slot allowed after
    # releasing S0: WT eigenvalues 32 and 12. Integer arithmetic.
    Z=np.stack([residual(M).ravel() for M in V],axis=1)
    coeff=exact_kernel(Z)
    assert len(coeff)==1,coeff
    from math import lcm
    c=coeff[0]
    l=lcm(*(v.denominator for v in c)); combo=[int(v*l) for v in c]
    y=sum(z*a for z,a in zip(combo,V,strict=True))
    assert not residual(y).any()
    # S0 projection is nonzero, so this lift is not in the old kernel.
    added=WT(y)-12*y
    assert added.any() and np.array_equal(WT(added),32*added)
    B=C@G
    assert np.array_equal(B,B.transpose(0,2,1))
    # Symmetrized cubic integrability of D_(a chi_b)=0 gives this
    # independent constant map from Sym^3 S to V x S.
    witness=[]
    for a,b,c in combinations_with_replacement(range(D),3):
        z=np.zeros((N,D),dtype=np.int64)
        z[:,a]+=B[:,b,c];z[:,b]+=B[:,a,c];z[:,c]+=B[:,a,b]
        witness.append(z.ravel())
    M=np.array(witness,dtype=np.int64)
    out.mkdir(parents=True,exist_ok=True)
    (M%257).T.astype('<u2').tofile(out/'integrability-257.u16c')
    (M%509).T.astype('<u2').tofile(out/'integrability-509.u16c')
    H=np.stack([S,y],axis=0).astype('<i2')
    assert np.array_equal(H,np.stack([S,y],axis=0))
    np.savez_compressed(out/'exact-witnesses.npz',forms=forms4,gaussian_integer_witnesses=H)
    data=dict(schema='11d-selected-relax-S0-exact-witnesses-v1',
              fixture_sha256=sha256(fixture.read_bytes()).hexdigest(),
              invariant_lift=1,three_form_irrep_lift=165,
              three_form_combination=combo,new_lift_projection_nonzero=int(np.count_nonzero(added)),
              wt_spectrum_allowed=[12,32],integrability_matrix_shape=M.shape,
              exact_payload_sha256=sha256((out/'exact-witnesses.npz').read_bytes()).hexdigest())
    (out/'exact-witnesses.json').write_text(json.dumps(data,indent=2,sort_keys=True)+'\n')
    print(data,flush=True)


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('fixture','out'):a.add_argument(k,type=Path)
    build(**vars(a.parse_args()))
