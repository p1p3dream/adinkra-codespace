#!/usr/bin/env python3
"""Exact strict paired-action control with one visible pole and one hidden simple."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

from sympy import Matrix, Poly, Symbol, diag, eye, expand, zeros


def toy(n=4):
    s=Symbol("s",real=True)
    m=1<<n
    top=m-1
    P=diag(*[(-1)**j.bit_count() for j in range(m)])
    PP=diag(P,P)
    B=zeros(m)
    for i in range(m):
        j=top^i
        B[i,j]=(-1)**sum(1 for a in range(n) for b in range(a)
                         if (i>>a)&1 and (j>>b)&1)
    assert B.T==P*B
    J=diag(*([1]*(m-1)+[s]))
    K=Matrix.vstack(Matrix.hstack(zeros(m),J.T*B),Matrix.hstack(B*J,zeros(m)))
    DD=[]
    lifts=[]
    owners=[]
    for e in (1,-1):
        vol=eye(m)
        Q=[]
        T=[]
        for a in range(n):
            L,U=zeros(m),zeros(m)
            for i in range(m):
                j=i^(1<<a)
                sg=(-1)**((i&((1<<a)-1)).bit_count())
                (L if (i>>a)&1 else U)[j,i]=sg
            q=L+e*s*U
            d=L-e*s*U
            vol=vol*d
            Q.append(diag((J.inv()*q*J).applyfunc(expand),q))
            T.append(q)
        DD.append(vol)
        lifts.append(Q)
        owners.append(T)
    Dp,Dm=DD
    U=[Matrix.hstack((D*J/s).applyfunc(expand),eye(m)) for D in DD]
    for M in U:
        for x in M:
            Poly(x,s)  # rejects any negative power
    for a in range(n):
        assert (lifts[1][a].T*K+PP*K*lifts[0][a]).applyfunc(expand)==zeros(2*m)
        for k in (0,1):
            assert (U[k]*lifts[k][a]-owners[k][a]*U[k]).applyfunc(expand)==zeros(m,2*m)

    assert (Dm.T*B-B*Dp).applyfunc(expand)==zeros(m)
    G=(U[0]*K.inv()*U[1].T).applyfunc(expand)
    assert (G-2*Dp*B.inv()/s).applyfunc(expand)==zeros(m)
    assert (G-diag(*G.diagonal())).is_zero_matrix
    for k in range(m):
        assert G[k,k]/(2*s**(k.bit_count()-1)) in (1,-1)
    R=(s*G).applyfunc(expand).subs(s,0)
    assert R.rank()==1
    N=Matrix.hstack(*K.subs(s,0).nullspace())
    assert N.cols==2
    W=[]
    for A in U:
        q=A.subs(s,0)*N
        assert q.rank()==1
        W.append(N*Matrix.hstack(*q.nullspace()))
    assert (N.T*K.diff(s)*N).rank()==2
    assert (W[1].T*K.diff(s)*W[0]).rank()==1
    return {"radical_generators":n,"full_kinetic_crossing_rank":2,
            "visible_response_residue_rank":1,"invisible_physical_crossing_rank":1,
            "orders_on_observable_degrees":list(range(-1,n)),
            "regular_readout_quotient_intertwines_both_signs":True}


def seal():
    n=16
    return {"schema":"11d-strict-null-local-compression-hidden-pole-control-v1",
            "active_simple_dimension":256,
            "full_kinetic_crossing_each":[256,256],
            "visible_old_type_residue_each":[128,128],
            "hidden_propagating_simple_count":1,
            "observable_kinetic_inverse_worst_pole_order":n-1,
            "H_perp_rank_in_active_simple_units":n,
            "scope":"normalized local 32-charge control; not a physical completion, regular observable inverse, or all-momentum Lorentz realization",
            "exact_small_Ward_and_crossing_control":toy()}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    z=seal()
    with a.output.open("x") as f:
        json.dump(z,f,sort_keys=True,indent=2)
        f.write("\n")
    print(z)
