#!/usr/bin/env python3
"""Compact actual-image checks for the completed linked symplectic D gauge."""
from argparse import ArgumentParser
import json
from pathlib import Path

from sympy import Matrix, eye, zeros

from seal_component_euler_action_signature import sha


def delta_pair_control():
    n=16
    C=[zeros(n) for _ in range(4)]
    W=[zeros(n) for _ in range(4)]
    for x in range(n):
        for j in range(4):
            b=1<<j
            val=(-1)**((x&(b-1)).bit_count())
            (C if x&b else W)[j][x^b,x]=val
    out=[]
    for q in (-1,0,1):
        D=[C[i]-a*W[i] for i,a in enumerate((1,-q,1,-q))]
        L=sum(((D[i+1]*D[i]-D[i]*D[i+1])/2 for i in (0,2)),zeros(n))
        # Raw readout and first link, with two radical pairs.
        H=(q*q*eye(n)).row_join(L)
        G=L.col_join(-q*q*eye(n))
        assert H*G==zeros(n)
        rp=L.T.rref()[1]
        cp=L.rref()[1]
        R=L.extract(rp,cp)
        assert R.det()!=0
        # These are the explicit determinantal syzygy columns Z, not
        # a choice of extra kernel made independently at this fibre.
        Z=[]
        for j in range(n):
            if j not in cp:
                z=eye(n)[:,j]*R.det()
                for i,k in enumerate(cp):
                    z[k]=-(R.adjugate()*L.extract(rp,[j]))[i]
                Z.append(z)
        Z=Matrix.hstack(*Z)
        assert L*Z==zeros(n,Z.cols)
        Gplus=G.row_join(zeros(n,Z.cols).col_join(Z))
        assert H*Gplus==zeros(n,Gplus.cols)
        record=[q,H.rank(),G.rank(),Gplus.rank(),Z.rank()]
        assert record==[q,8 if q==0 else 16,8 if q==0 else 16,16,8]
        out.append(record)
    return out


def boolean_control():
    # Four commuting square-zero slots: quotient by their sum has top
    # degree 2 of dimension 2; principal ideal has one-dimensional socle.
    n=16
    X=[]
    for i in range(4):
        B=zeros(n)
        for j in range(n):
            if not (j&(1<<i)):
                B[j|(1<<i),j]=1
        X.append(B)
    L=sum(X,zeros(n))
    I=Matrix.hstack(*L.columnspace())
    J=Matrix.hstack(*(B*I for B in X))
    S=Matrix.vstack(*(B*I for B in X))
    assert I.cols==10 and I.cols-J.rank()==1 and I.cols-S.rank()==1
    assert n-Matrix.hstack(L,*X).rank()==1
    last=[i for i in range(n) if i.bit_count()==2]
    low=[i for i in range(n) if i.bit_count()==1]
    assert len(last)-L.extract(last,low).rank()==2
    return {"slots":4,"principal_ideal_dimension":10,"ideal_top_socle":[1,1],
            "quotient_top":1,"quotient_socle_lower_bound":2}


def seal(tensor,scalar):
    t,a=(json.loads(p.read_bytes()) for p in (tensor,scalar))
    assert a["source_sha256"]["exterior"]==sha(tensor)
    d=t["generic_quotient_even_odd_each"]
    k=a["generic_and_null_quotient_dimension_each_parity"]
    m=a["active_corner_top"]
    tail=a["boolean_residual_hilbert_dimensions"][-1]
    assert (d,k,m,tail)==(1063004405760,208753459200,126720,1430)
    top=2*m
    socle=(1+tail)*m
    floor=128*(socle-top)
    assert floor==23178608640
    return {
        "schema":"11d-linked-symplectic-D-completed-actual-gauge-v1",
        "source_sha256":{"tensor":sha(tensor),"scalar_D_gauge":sha(scalar)},
        "central_link_exponent":8,
        "linked_gauge_without_syzygy_rank_drop_each":k,
        "completed_linked_extra_gauge_rank_each_generic_and_null":d,
        "actual_linked_quotient_each_generic_and_null":d,
        "actual_null_summand_dimensions_each":{"quotient_by_L":k,"image_of_L":d-k},
        "null_reduced_top":top,"null_reduced_socle_lower_bound":socle,
        "minimum_null_Euler_each_parity_any_paired_Ward_kinetic":floor,
        "readout_tensor_kinetic_has_no_extra_nonnull_modes":True,
        "compact_link_control_q_readout_listed_completed_syzygy_ranks":delta_pair_control(),
        "compact_boolean_control":boolean_control(),
        "scope":"two exterior fields, actual linked shift with determinantal parameter kernel completed, inherited old gauge; no exact polynomial old pullback or physical realization"
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for field in ("tensor","scalar","output"):
        p.add_argument(field,type=Path)
    a=p.parse_args()
    z=seal(a.tensor,a.scalar)
    with a.output.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
