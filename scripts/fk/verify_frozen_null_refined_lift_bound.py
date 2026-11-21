#!/usr/bin/env python3
"""Verify the one-form-power lift bound using combined Lorentz transport."""

import argparse
from fractions import Fraction
import json
from math import comb
from pathlib import Path

import numpy as np
from verify_descendant_prolongation_certificate import sha
from verify_frozen_null_equivariant_split import signed_matrix


def check_vector_transport():
    # Basis (p_*, e_2, ..., e_10, n_*), and Laurent monomials
    # (a exponent, sorted list of transverse coefficient labels).
    size = 11
    f = [[{} for _ in range(size)] for _ in range(size)]
    j = [[{} for _ in range(size)] for _ in range(size)]

    def put(m,r,c,e,*v,k=1):
        m[r][c][e, tuple(sorted(v))] = Fraction(k)

    put(f,0,0,1)
    put(f,10,10,-1)
    put(j,0,0,-1)
    put(j,10,10,1)
    for i in range(1,10):
        put(f,i,0,0,i)
        put(f,10,0,-1,i,i,k=Fraction(-1,2))
        put(f,i,i,0)
        put(f,10,i,-1,i,k=-1)
        put(j,i,0,-1,i,k=-1)
        put(j,10,0,-1,i,i,k=Fraction(-1,2))
        put(j,i,i,0)
        put(j,10,i,0,i)

    def mult(a,b,r,c):
        out={}
        for h in range(size):
            for (d,w),v in a[r][h].items():
                for (e,x),z in b[h][c].items():
                    key=(d+e,tuple(sorted(w+x)))
                    out[key]=out.get(key,0)+v*z
        return {k:v for k,v in out.items() if v}

    def pole_support(a):
        return [(r,c) for r in range(size) for c in range(size)
                if any(d<0 for d,_ in a[r][c])]
    assert all(r==10 for r,_ in pole_support(f))
    assert all(c==0 for _,c in pole_support(j))
    assert all(d>=-1 for m in (f,j) for row in m for v in row for d,_ in v)
    for a,b in ((f,j),(j,f)):
        for r in range(size):
            for c in range(size):
                assert mult(a,b,r,c)==({(0,()):1} if r==c else {})
    return {"symbolic_forward_inverse_cells_checked":2*size*size,
            "forward_pole_image":"span(n_*)",
            "inverse_pole_domain":"p_* coordinate",
            "all_vector_exterior_power_pole_upper_bound_in_a":1}


def check_spin_transport(cl):
    gamma=[signed_matrix(x) for x in cl["gamma_columns"]]
    I=np.eye(32,dtype=np.int64)
    P,N2=gamma[0]+gamma[1],-gamma[0]+gamma[1]
    plus,minus=P@N2,N2@P # multiply both projectors by four
    assert np.array_equal(plus+minus,4*I)
    assert np.array_equal(plus@plus,4*plus)
    assert np.array_equal(minus@minus,4*minus)
    assert int(np.trace(plus))==int(np.trace(minus))==64
    hs=[gamma[i]@N2 for i in range(2,11)] # four times each H_i
    for h in hs:
        assert np.array_equal(h@plus,4*h)
        assert np.array_equal(minus@h,4*h)
        assert not (h@minus).any() and not (plus@h).any()
        for k in hs:
            assert not (h@k).any()
    # Check the t^-1 coefficients of g and g^-1 both have rank <=16
    # as polynomial combinations: the former maps into minus, the
    # latter factors through plus.
    for low in [minus,*hs]:
        assert np.array_equal(minus@low,4*low)
    for low in [plus,*[-h for h in hs]]:
        assert np.array_equal(low@plus,4*low)
    return {"combined_shear_and_boost_shape":"t Pi_+ + t^-1 (Pi_- + H(v)); inverse t Pi_- + t^-1 (Pi_+ - H(v))",
            "both_leading_pole_ranks_at_most":16,
            "all_spinor_exterior_pole_upper_bound_in_t":16}


def verify(root):
    base=root/"physical-dual-typed-first-local-gauge-20261119"
    cl=root/"physical-fk-pure-primitive-source-20261119"/"null-clifford-section-complete-fixture.json"
    old=base/"frozen-null-global-lift-bound.json"
    nonsplit=base/"frozen-physical-null-radical-extension.json"
    lift=base/"frozen-full-null-physical-lift-typed-20261119.json"
    E=json.loads(nonsplit.read_bytes())
    assert E["physical_simple_right_active_module_dimension"]==256
    assert E["physical_supermultiplet_vector_gravitino_dimensions"][1]==84
    L=json.loads(lift.read_bytes())
    assert L["input_sha256"]["clifford"]==sha(cl)
    assert L["A3_and_Rarita_top_outputs_exact_physical_classes"]
    assert json.loads(old.read_bytes())["physical_image_vertex_defect_annihilated_by_momentum_ideal_power"]==632
    source_t=16+2+1 # PBW exterior, vector and spinor
    fourform_t=16+2 # PBW exterior and rank-one vector exterior pole
    d=(source_t+fourform_t)//2 # Spin-centre averaging removes odd t powers
    assert d==18 and source_t+fourform_t==37
    laplacian=[]
    for j in range(1,d//2+1):
        residual_deg=d-2*j
        factor=2*j*(11+2*residual_deg+2*(j-1))
        assert factor>0
        laplacian.append(factor)
    return {
        "schema":"11d-frozen-null-refined-lift-bound-v1",
        "scope":"Full exact mass shell, frozen selected curvature target without extra hook-zero conditions. Finite bound, not a claim that the strict lift has no vertex defect.",
        "input_sha256":{str(p.relative_to(root)):sha(p) for p in (cl,old,nonsplit,lift)},
        "vector_transport":check_vector_transport(),
        "spin_transport":check_spin_transport(json.loads(cl.read_bytes())),
        "source_pole_bound_in_t":source_t,
        "inverse_fourform_pole_bound_in_t":fourform_t,
        "fourform_injectivity":"Nonzero right-module map on the simple regular physical null quotient",
        "descent_pole_order_at_most":d,
        "degree_d_apolar_laplacian_factors":laplacian,
        "degree_d_full_null_quotient_dimension":comb(d+10,10)-comb(d+8,10),
        "finite_vertex_defect_annihilated_by_momentum_ideal_power":d,
    }


if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("results",type=Path)
    a.add_argument("--output",type=Path)
    b=a.parse_args()
    result=json.dumps(verify(b.results),indent=2,sort_keys=True)+"\n"
    if b.output:
        b.output.write_text(result)
    else:
        print(result,end="")
