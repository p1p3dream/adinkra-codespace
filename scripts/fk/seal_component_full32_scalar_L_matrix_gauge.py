#!/usr/bin/env python3
"""Rank quantum and radical-socle gap for arbitrary polynomial scalar-L gauge matrices."""
from argparse import ArgumentParser
import json
from math import comb
from pathlib import Path

from sympy import Matrix, QQ, Symbol, eye, zeros
from sympy.matrices.normalforms import smith_normal_form

from seal_component_euler_action_signature import sha


def choose(n,k):
    return comb(n,k) if 0<=k<=n else 0


def rows(n):
    entries=[]
    for e in range(1,n+1):
        hc=[max(0,choose(n,k)-choose(n,k-e)) for k in range(n+1)]
        hi=max(k for k,v in enumerate(hc) if v)
        entries.append({"smith_exponent":e,"quotient_length":sum(hc),
                        "last_degree":hi,"last_degree_dimension":hc[hi]})
    return entries


def matrix_control():
    x=Symbol("x")
    F=Matrix(((x,x**2),(x**2,x**3+x**4)))
    S=smith_normal_form(F,domain=QQ.poly_ring(x))
    assert S==Matrix(((x,0),(0,x**4)))
    n=4
    A=zeros(1<<n)
    for w in range(1<<n):
        for j in range(n):
            if not w&(1<<j):
                A[w|(1<<j),w]=1
    M=A.row_join(A**2).col_join((A**2).row_join(A**3+A**4))
    smith_rank=(A.row_join(zeros(1<<n))).col_join(zeros(1<<n).row_join(A**4)).rank()
    assert smith_rank==M.rank()==11
    table=rows(n)
    for t in table:
        e=t["smith_exponent"]
        assert (1<<n)-(A**e).rank()==t["quotient_length"]
    return {"boolean_slots":n,"size_two_non_diagonal_smith_exponents":[1,4],
            "same_dense_actual_null_rank":smith_rank,"boolean_exponent_checks":table}


def seal(tensor, quad, graded, linked):
    e,a,b,c=(json.loads(p.read_bytes()) for p in (tensor,quad,graded,linked))
    assert a["source_sha256"]["exterior"]==b["source_sha256"]==sha(tensor)
    assert c["source_sha256"]["scalar_D_gauge"]==sha(quad)
    n=e["exact_null_charge_rank"]
    assert n==16 and e["analytic_old_gauge_ranks_at_nonzero_p"]==[56,32]
    old=231+352-56-32
    quantum=old*2**15
    m=a["active_corner_top"]
    assert quantum==16220160==128*m
    data=rows(n)
    least=min(t["last_degree_dimension"] for t in data)
    assert least==15
    assert data[0]["last_degree_dimension"]==1430 and data[0]["quotient_length"]==12870
    gap=(least-1)*m
    euler=128*gap
    assert euler==227082240
    assert b["sharp_single_fibre_graded_intertwiner_floor_each_parity"]==3111680
    return {
        "schema":"11d-exterior-polynomial-scalar-L-matrix-gauge-obstruction-v1",
        "source_sha256":{k:sha(p) for k,p in (("exterior",tensor),("scalar_L",quad),
                        ("graded_Ward_floor",graded),("completed_non_scalar_link_control",linked))},
        "rank_change_quantum_each_parity":quantum,
        "boolean_smith_exponents_1_to_16":data,
        "minimum_socle_minus_top_reduced_per_nonfree_smith_block":gap,
        "minimum_Euler_each_parity_if_any_nonfree_smith_block":euler,
        "minimum_nonzero_Euler_each_parity_if_free_and_nonzero_quotient":3111680,
        "small_non_diagonal_control":matrix_control(),
        "scope":"arbitrary finite extra gauge matrices with scalar polynomial entries in L and q, acting on repeated identical exterior-old field copies; excludes no other covariant gauge maps or constraints"
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for field in ("tensor","quad","graded","linked","output"):
        p.add_argument(field,type=Path)
    a=p.parse_args()
    z=seal(a.tensor,a.quad,a.graded,a.linked)
    with a.output.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
