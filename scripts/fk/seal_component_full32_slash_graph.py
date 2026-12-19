#!/usr/bin/env python3
"""Exact small graph control and factorized null lower bounds for linked slash gauges."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

from sympy import Matrix, MatrixBase, eye, zeros


def rank(a:MatrixBase):
    return a.to_DM().rank()


def controls():
    n=2
    dim=1<<n
    contractions=[]
    for a in range(n):
        m=zeros(dim)
        for mask in range(dim):
            if mask&(1<<a):
                s=(-1)**((mask&((1<<a)-1)).bit_count())
                m[mask^(1<<a),mask]=s
        contractions.append(m)
    out=[]
    detected=0
    for t in (-2,0,2):
        d=[i+t*i.T for i in contractions]
        Q=[i-t*i.T for i in contractions]
        assert all(q*a+a*q==zeros(dim) for q in Q for a in d)
        A=Matrix.hstack(*d)
        G=Matrix.vstack(A,t*eye(n*dim))
        L=Matrix.hstack(t*eye(dim),-A)
        assert L*G==zeros(dim,n*dim)
        if t:
            detected+=sum(x!=0 for x in Matrix.hstack(t*eye(dim),A)*G)
        K=L.T*L
        rA,rG,rL,rK=map(rank,(A,G,L,K))
        assert (rA,rG,rL,rK)==((dim,n*dim,dim,dim) if t else (3,3,3,3))
        out.append({"parameter":t,"rank_A_G_L_K":[rA,rG,rL,rK],
                    "quotient_dimension":(n+1)*dim-rG,
                    "Euler_dimension":(n+1)*dim-rG-rK})
    assert detected
    return {"toy_exterior_dimension":dim,"fibres":out,"wrong_link_sign_detected_cells":detected}


def seal(ext):
    source=json.loads(ext.read_bytes())
    active=source["exact_null_charge_rank"]
    assert active==16
    radical=32-active
    raw_old=(231,352)
    gauges=source["analytic_old_gauge_ranks_at_nonzero_p"]
    old_fields=sum(raw_old)-sum(gauges)
    old_rank_at_null=sum(source["exact_null_kinetic_ranks"])
    assert old_fields==495 and old_rank_at_null==239
    main_each=old_fields*2**(active-1)
    generic_quotient_each=old_fields*2**(active+radical-1)
    rank_bound_each=old_rank_at_null*2**(active+radical-1)
    conservative=generic_quotient_each-rank_bound_each
    assert main_each==16220160 and conservative==2**39
    return {"schema":"11d-full32-slash-linked-graph-scope-v1",
            "exterior_receipt_sha256":sha256(ext.read_bytes()).hexdigest(),
            "null_source_A_image_each_after_old_gauge":generic_quotient_each-main_each,
            "null_listed_gauge_surviving_main_Euler_modes_each":main_each,
            "generic_field_quotient_each":generic_quotient_each,
            "null_middle_kinetic_rank_upper_bound_each":rank_bound_each,
            "null_Euler_mode_lower_bound_each_for_any_polynomial_Noether_completion":conservative,
            "small_exact_graph_controls":controls(),
            "scope":"q-linked slash graph and its factorized kinetic only; see algebraic proof"}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("exterior",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    z=seal(a.exterior)
    with a.output.open("x") as f:
        json.dump(z,f,sort_keys=True,indent=2)
        f.write("\n")
    print(z["null_listed_gauge_surviving_main_Euler_modes_each"],
          z["null_Euler_mode_lower_bound_each_for_any_polynomial_Noether_completion"],
          z["small_exact_graph_controls"])
