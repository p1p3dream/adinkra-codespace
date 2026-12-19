#!/usr/bin/env python3
"""Ranks and a sign control for the exterior symplectic D-quadratic gauge."""
from argparse import ArgumentParser
from itertools import combinations
import json
from math import comb
from pathlib import Path

from sympy import Matrix, Symbol, eye, zeros

from seal_component_euler_action_signature import sha


def paired_control():
    q=Symbol("q")
    n=4
    dims=2**n
    ins=[zeros(dims) for _ in range(n)]
    wedges=[zeros(dims) for _ in range(n)]
    top=zeros(dims)
    for w in range(dims):
        for a in range(n):
            b=1<<a
            s=(-1)**((w&(b-1)).bit_count())
            if w&b:
                ins[a][w^b,w]=s
            else:
                wedges[a][w^b,w]=s
        v=w^(dims-1)
        top[w,v]=(-1)**sum(i>j for i in range(n) if w&(1<<i) for j in range(n) if v&(1<<j))
    kap=(1,-q,1,-q)

    def operators(s):
        D=[ins[i]-s*kap[i]*wedges[i] for i in range(n)]
        Q=[ins[i]+s*kap[i]*wedges[i] for i in range(n)]
        L=zeros(dims)
        for a in (0,2):
            L+=(D[a+1]*D[a]-D[a]*D[a+1])/2
        return Q,L.applyfunc(lambda r:r.expand())

    Q,L=operators(1)
    _,Lm=operators(-1)
    assert Lm.T*top==top*L
    for Qa in Q:
        assert (Qa*L-L*Qa).applyfunc(lambda r:r.expand())==zeros(dims)
    P=(L*L-4*q*eye(dims)).applyfunc(lambda r:r.expand())
    assert (L*P).applyfunc(lambda r:r.expand())==zeros(dims)
    sample=[]
    for value in (-1,0,1):
        A=L.subs(q,value)
        p=P.subs(q,value)
        sample.append([value,A.rank(),p.rank()])
        assert A.rank()==8 and p.rank()==(4 if value==0 else 8)
    # On the null quotient, image of the contractions plus gauge has
    # codimension four. Compare against the formula for two radical slots.
    A=L.subs(q,0)
    j=A.row_join(Q[1].subs(q,0)).row_join(Q[3].subs(q,0))
    assert dims-j.rank()==4
    return {"charges":4,"exterior_size":dims,"A_and_cofactor_ranks_by_q":sample,
            "null_quotient_top":4,"opposite_Berezin_sign_and_Q_descent":True}


def seal(exterior, floor):
    a,b=(json.loads(p.read_bytes()) for p in (exterior,floor))
    assert b["source_sha256"]==sha(exterior)
    assert a["exact_null_charge_rank"]==16
    assert a["exact_null_kinetic_ranks"]==[47,192]
    assert a["analytic_old_gauge_ranks_at_nonzero_p"]==[56,32]
    old=231+352-56-32
    states=comb(16,8)
    last=states-comb(16,7)
    assert (old,states,last)==(495,12870,1430)
    multiplicity=old*2**16//256
    assert multiplicity==126720
    quotient=old*2**15*states
    original=old*2**31
    assert original==a["generic_quotient_even_odd_each"]
    null_cofactor_rank=(47+192)*2**15
    general_floor=128*multiplicity*(last-1)
    assert general_floor==23178608640
    return {
        "schema":"11d-symplectic-quadratic-D-actual-gauge-v1",
        "source_sha256":{"exterior":sha(exterior),"graded_floor":sha(floor)},
        "generic_and_null_actual_extra_gauge_rank_each_parity":original-quotient,
        "generic_and_null_quotient_dimension_each_parity":quotient,
        "boolean_residual_hilbert_dimensions":[comb(16,r)-(comb(16,r-1) if r else 0) for r in range(9)],
        "active_corner_top":multiplicity,
        "active_corner_socle_lower_bound":last*multiplicity,
        "arbitrary_paired_Ward_null_Euler_floor_each_parity":general_floor,
        "cofactor_polynomial_q_multipliers":[4*j*j for j in range(1,9)],
        "cofactor_generic_Euler_each_parity":0,
        "cofactor_null_kinetic_rank_each_parity":null_cofactor_rank,
        "cofactor_null_Euler_each_parity":quotient-null_cofactor_rank,
        "compact_exact_paired_control":paired_control(),
        "scope":"actual inherited gauge plus full image of the scalar symplectic D-quadratic map; no old-action pullback or physical realization"
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for field in ("exterior","floor","output"):
        p.add_argument(field,type=Path)
    a=p.parse_args()
    z=seal(a.exterior,a.floor)
    with a.output.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
