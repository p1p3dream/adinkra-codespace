#!/usr/bin/env python3
"""Exact checks for the null radical module of the saturated slash graph."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path

from sympy import Matrix, eye, zeros


def rank(x):
    return x.to_DM().rank()


def toy(n=4):
    m=1<<n
    full=m-1
    cs=[]
    for i in range(n):
        C=zeros(m)
        for v in range(m):
            if v&(1<<i):
                C[v^(1<<i),v]=(-1)**(v&((1<<i)-1)).bit_count()
        cs.append(C)

    # Lattice basis has q times the top form, other forms unchanged.
    # Use q=2, 3 and exact rational matrices before direct null reduction.
    def at(q, scale_top=True):
        B=eye(m)
        if scale_top:
            B[full,full]=q
        return [B.inv()*(C+q*C.T)*B for C in cs]

    Ds=[]
    for C in cs:
        M=C.copy()
        M[:,full]=zeros(m,1)
        M[full,:]=C.T[full,:]
        Ds.append(M)
    for q in (2,3):
        expected=[D+q*(p-D)/2 for p,D in zip(at(2),Ds)]
        assert at(q)==expected
        for i,j in combinations_with_replacement(range(n),2):
            Q=at(q)
            assert Q[i]*Q[j]+Q[j]*Q[i]==2*q*int(i==j)*eye(m)

    assert all(Ds[i]*Ds[j]+Ds[j]*Ds[i]==zeros(m) for i,j in combinations_with_replacement(range(n),2))
    regular_soc=m-rank(Matrix.vstack(*cs))
    regular_top=m-rank(Matrix.hstack(*cs))
    soc=m-rank(Matrix.vstack(*Ds))
    top=m-rank(Matrix.hstack(*Ds))
    assert (regular_soc,regular_top,soc,top)==(1,1,2,n)
    full_product=eye(m)
    for g in Ds:
        full_product*=g
    assert full_product==zeros(m)
    return {"radical_generators":n,"regular_socle_top":[regular_soc,regular_top],
            "saturated_socle_top":[soc,top],"saturated_full_radical_product_rank":rank(full_product),
            "wrong_unsaturated_specialization_changes_socle":soc!=regular_soc}


def seal(graph):
    data=json.loads(graph.read_bytes())
    d=data["generic_field_quotient_each"]
    k=data["null_listed_gauge_surviving_main_Euler_modes_each"]
    gs=data["null_source_A_image_each_after_old_gauge"]
    assert gs==d-k
    listed=32*d-gs
    assert listed==32953152798720
    radical=16
    active_simple=256
    copies=126720
    assert 2*d==copies*active_simple*2**radical
    soc,top=2*copies,radical*copies
    min_kernel=(top-soc+radical-1)//radical
    assert min_kernel==110880
    physical_parity_lower=min_kernel*(active_simple//2)
    assert physical_parity_lower==14192640
    return {"schema":"11d-full32-saturated-slash-graph-null-gate-v1",
            "linked_graph_source_sha256":sha256(graph.read_bytes()).hexdigest(),
            "listed_graph_gauge_rank_drop_each":listed,
            "saturated_graph_gauge_rank_drop_each_at_nonzero_null":0,
            "saturated_null_radical_module_dimension_per_copy":2**radical,
            "saturated_null_radical_module_socle_top_per_copy":[2,radical],
            "active_morita_multiplicity_copies":copies,
            "source_and_target_socle_dimensions":[soc,top],
            "arbitrary_invariant_kinetic_morita_kernel_lower_bound":min_kernel,
            "arbitrary_invariant_kinetic_null_Euler_modes_lower_bound_each":physical_parity_lower,
            "small_exact_lattice_control":toy(),
            "scope":"arbitrary invariant kinetic descending against the saturated slash graph gauge, with its fixed exterior parity action; proof in companion document"}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("graph",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    z=seal(a.graph)
    with a.output.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
    print(z["listed_graph_gauge_rank_drop_each"],z["arbitrary_invariant_kinetic_null_Euler_modes_lower_bound_each"],
          z["small_exact_lattice_control"])
