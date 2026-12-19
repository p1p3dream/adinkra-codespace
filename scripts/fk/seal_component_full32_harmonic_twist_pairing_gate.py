#!/usr/bin/env python3
"""Exact rank-variety controls for Ward pairing of twisted harmonic gauges."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import product
import json
from math import comb
from pathlib import Path

from sympy import I, Matrix, Poly, QQ, Symbol, eye, zeros
from sympy.matrices.normalforms import smith_normal_form


def toy(n=4):
    size=1<<n
    t=Symbol("t")
    U=[zeros(size) for _ in range(n)]
    for i,k in product(range(n),range(size)):
        v=k^(1<<i)
        sign=(-1)**((k&((1<<i)-1)).bit_count())
        if k==0:
            continue                         # weighted constant multiplies to pi x_i
        if not (k>>i)&1 or v==0:
            U[i][v,k]=sign                  # wedge, or square to weighted constant
    assert all(a*b+b*a==zeros(size) for a,b in product(U,U))
    d=U[0]+t*U[1]

    def torsion_entries(a):
        S=smith_normal_form(a,domain=QQ.poly_ring(t))
        entries=[Poly(S[i,i],t).monic() for i in range(min(S.shape)) if S[i,i]]
        return [str(p.as_expr()) for p in entries if p.degree()>0]
    assert torsion_entries(d)==["t**2 + 1"]

    def quotient(j):
        inds=[i for i in range(size) if i!=j]
        v=eye(size)[:,j]
        assert d*v==zeros(size,1)
        return d.extract(inds,inds),v

    result=[]
    for key,j,status in (("weighted_constant",0,True),("full_exterior_word",size-1,False)):
        bar,v=quotient(j)
        D=d.subs(t,I)
        # The line is nonzero in fibre cohomology iff it is not a boundary.
        assert (D.row_join(v).rank()>D.rank())==status
        den=torsion_entries(bar)
        assert den==([] if status else ["t**2 + 1"])
        assert torsion_entries(bar.T)==den
        result.append({"line":key,"induced_map_to_quadric_homology_nonzero":status,
                       "quotient_smith_torsion":den,
                       "torsion_length_on_projective_line":0 if status else 2,
                       "torsion_free_H0_degree_by_exact_sequence":-1 if status else 1})
    return {"radical_generators":n,"unquotiented_smith_torsion":torsion_entries(d),
            "line_controls":result}


def seal(source):
    raw=source.read_bytes()
    assert json.loads(raw)["second_normal_syzygy_socle_top"]==[16,135]
    n=16
    h=[comb(r+14,14)+comb(r+13,14) for r in range(n+1)]
    defects=[0,2-h[1]]+[h[r-1]-h[r] for r in range(2,n+1)]
    # Test the representation-ring convolution after taking dimension.
    D=[(-1)**j*comb(n,j) for j in range(n+1)]
    E=[D[0]]
    for j in range(1,n+1):
        E.append(D[j]-E[-1])
    assert [sum(E[j-r]*defects[r] for r in range(1,j+1))
            for j in range(n+1)]==[D[j]-({0:1,1:-2,2:1}.get(j,0)) for j in range(n+1)]
    assert sum(E[n-r]*defects[r] for r in range(1,n+1))==1
    return {"schema":"11d-harmonic-twist-quadric-homology-Ward-pairing-obstruction-v1",
            "harmonic_gauge_gate_sha256":sha256(raw).hexdigest(),
            "finite_character_identity_max_degree":n,
            "finite_character_identity_unit_after_dimension":1,
            "quadric_degrees_per_generic_projective_line":2,
            "quotient_free_H0_degree_by_line_visibility":[1,-1],
            "quotient_H0_torsion_length_change_by_line_visibility":[0,-2],
            "one_active_simple_possible_for_finite_twisted_sums_with_equal_torsion_count_at_both_momentum_signs":False,
            "exact_small_smith_control":toy()}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("harmonic_gate",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    z=seal(a.harmonic_gate)
    with a.output.open("x") as f:
        json.dump(z,f,sort_keys=True,indent=2)
        f.write("\n")
    print(z["finite_character_identity_unit_after_dimension"],z["exact_small_smith_control"])
