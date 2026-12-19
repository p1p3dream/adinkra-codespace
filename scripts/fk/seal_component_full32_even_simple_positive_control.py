#!/usr/bin/env python3
"""Exact finite strict (2,4) chiral control with four active physical simples."""
from argparse import ArgumentParser
from itertools import combinations_with_replacement
import json
from pathlib import Path

import numpy as np
from sympy import I, Matrix


def rank(x):
    return Matrix(x.tolist()).to_DM().rank()


def seal():
    n=6
    dim=1<<n
    top=dim-1
    rad=sum(1<<i for i in range(2,n))
    weight=np.array([int(i&rad==rad) for i in range(dim)])
    parity=np.array([(-1)**i.bit_count() for i in range(dim)])
    aa=np.diag(np.concatenate((parity,parity)))
    B=np.zeros((dim,dim),dtype=np.int64)
    for i in range(dim):
        complement=top^i
        s=sum(1 for a in range(n) for b in range(a) if i&(1<<a) and complement&(1<<b))
        B[i,complement]=(-1)**s
    assert np.array_equal(B.T,parity[:,None]*B)

    def build(u,v):
        k=(u,u)+(v,)*4
        J=np.diag([v**int(w) for w in weight])
        Jm=np.diag([(-v)**int(w) for w in weight])
        K=np.block([[0*B,Jm.T@B],[B@J,0*B]])
        Q=[]
        for a in range(n):
            old=np.zeros_like(B)
            lifted=np.zeros_like(B)
            for j in range(dim):
                i=j^(1<<a)
                sgn=(-1)**(j&((1<<a)-1)).bit_count()
                contract=(j>>a)&1
                if a<2:
                    assert weight[i]==weight[j]
                    z=sgn if contract else sgn*k[a]
                    old[i,j]=lifted[i,j]=z
                else:
                    power=0 if contract else 1
                    lifted_power=power+weight[j]-weight[i]
                    assert lifted_power in (0,1)
                    old[i,j]=sgn*v**power
                    lifted[i,j]=sgn*v**lifted_power
            assert np.array_equal(J@lifted,old@J)
            Q.append(np.block([[lifted,0*B],[0*B,old]]))
        return Q,K

    checks=0
    for u,v in [(0,0),(1,0),(0,1),(2,-3),(-1,2)]:
        Q,K=build(u,v)
        Qm,Km=build(-u,-v)
        assert np.array_equal(Km.T,aa@K)
        for a in range(n):
            assert not (Qm[a].T@K+aa@K@Q[a]).any()
            for b in range(a,n):
                k=u if a<2 else v
                rhs=2*k*int(a==b)*np.eye(2*dim,dtype=np.int64)
                assert np.array_equal(Q[a]@Q[b]+Q[b]@Q[a],rhs)
                checks+=rhs.size
        if v:
            assert rank(K)==2*dim

    Q,K0=build(1,0)
    K1=build(1,1)[1]-K0                 # K is affine in v
    # Use a boost variable z with (u,v)->(z^2 u,z^-2 v).
    # The second field has an extra det(C) density, of weight +2.
    weights=np.array([(i&3).bit_count()-(i&rad).bit_count() for i in range(dim)])
    field_weights=np.concatenate((weights+2*weight,weights+2))
    assert not (K0*(field_weights[:,None]+field_weights[None,:])).any()
    assert not (K1*(field_weights[:,None]+field_weights[None,:]-2)).any()
    Qz=build(0,0)[0]
    Qu=build(1,0)[0]
    Qv=build(0,1)[0]
    for a in range(n):
        charge=-1 if a<2 else 1
        for shift,A in ((0,Qz[a]),(2,Qu[a]-Qz[a]),(-2,Qv[a]-Qz[a])):
            assert not (A*(shift+charge+field_weights[None,:]-field_weights[:,None])).any()
    cols=np.flatnonzero(~K0.any(axis=0))
    rows=np.flatnonzero(~K0.any(axis=1))
    assert cols.tolist()==rows.tolist()
    assert len(cols)==8
    assert not any(q[:,cols].any() for q in Q[2:])
    cross=K1[np.ix_(rows,cols)]
    assert rank(cross)==8
    ph=[]
    for p in (1,-1):
        slots=np.flatnonzero(np.diag(aa)[cols]==p)
        assert len(slots)==4 and rank(cross[np.ix_(slots,slots)])==4
        ph.append(len(slots))
    # At a concrete complex projective point of b(y)=0, the physical
    # inclusion has rank four in directional cohomology; fibre H itself
    # also contains the adjacent base-change Tor and has dimension eight.
    D=Matrix(Q[2].tolist())+I*Matrix(Q[3].tolist())
    assert D*D==Matrix.zeros(2*dim)
    P=Matrix(np.eye(2*dim,dtype=np.int64)[:,cols].tolist())
    image_rank=D.row_join(P).rank()-D.rank()
    directional_fibre_cohomology=2*dim-2*D.rank()
    assert image_rank==4 and directional_fibre_cohomology==8
    return {"schema":"strict-chiral-2-4-positive-even-simple-control-v1",
            "raw_field_dimensions_each":[64,64],
            "physical_dimensions_each":ph,"crossing_rank_each":ph,
            "active_simple_dimension":2,"reduced_active_simple_count":4,
            "generic_directional_sheaf_rank_on_quadric":4,
            "literal_isotropic_direction_fibre_H_rank":directional_fibre_cohomology,
            "literal_isotropic_physical_image_rank":image_rank,
            "squared_charge_control_cells":checks,
            "literal_boost_weight_checks":True,
            "nonnull_no_modes_and_no_gauge":True}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    z=seal()
    with a.output.open("x") as f:
        json.dump(z,f,sort_keys=True,indent=2)
        f.write("\n")
    print(z)
