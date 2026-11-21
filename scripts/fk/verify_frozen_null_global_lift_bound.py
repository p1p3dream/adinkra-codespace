#!/usr/bin/env python3
"""Check chart and denominator data for the frozen physical null image."""

import argparse
from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from verify_descendant_prolongation_certificate import sha
from verify_frozen_null_equivariant_split import signed_matrix


def check_clifford_chart(cl):
    g = [signed_matrix(x) for x in cl["gamma_columns"]]
    I = np.eye(32,dtype=np.int64)
    P,N2 = g[0]+g[1],-g[0]+g[1]
    assert not (P@P).any() and not (N2@N2).any()
    assert np.array_equal(P@N2+N2@P,4*I)
    plus4,minus4=P@N2,N2@P
    assert np.array_equal(plus4@plus4,4*plus4)
    assert np.array_equal(minus4@minus4,4*minus4)
    assert np.array_equal(plus4@P,P@minus4)
    assert np.array_equal(plus4@P,4*P)
    assert not (minus4@P).any() and not (P@plus4).any()
    assert int(np.trace(plus4))==int(np.trace(minus4))==64
    assert sum(int(any(col)) for col in N2.T)==16
    assert len({int(np.flatnonzero(col)[0]) for col in N2.T if col.any()})==16
    H4=[g[i]@N2 for i in range(2,11)]
    for i,h in enumerate(H4):
        assert not (N2@h).any() and not (h@N2).any()
        assert np.array_equal(h@P-P@h,4*g[i+2])
        for j,k in enumerate(H4):
            assert not (h@k).any()
            assert np.array_equal(h@g[j+2]-g[j+2]@h,-2*int(i==j)*N2)
            # U P U^-1 includes -|w|^2 Gamma(n)/2; verify its
            # homogeneous quadratic coefficient after clearing 16.
            assert np.array_equal(h@P@k+k@P@h,8*int(i==j)*N2)
    return {"active_spin_boost_plus_multiplicity":16,"active_spin_boost_minus_multiplicity":16,
            "spinor_unipotent_coefficient_axes":len(H4),"common_nilpotent_image_upper_rank":16,
            "null_shear_quadratic_and_sign_checks":81}


def denominator_bound():
    # Shear pole exponent in a and boost pole exponent in t, t^2=a.
    # Tensor products add the two bounds. Exterior powers of the 32-spinor
    # have shear degree at most 16 (common fixed image) and boost t-degree
    # at most 16 (the two spin weights each have multiplicity 16).
    pbw=(16,16)
    vector=(2,2)
    spinor=(1,1)
    gather=lambda *terms:tuple(sum(t[i] for t in terms) for i in range(2))
    source = {
        "frame":gather(pbw,vector,spinor),
        "scale":pbw,
    }
    target = {
        "riemann":gather(pbw,vector,vector,vector,vector),
        "fourform":gather(pbw,vector,vector,vector,vector),
        "rarita":gather(pbw,vector,vector,spinor),
    }
    pole2=lambda x:2*x[0]+x[1]
    a=max(map(pole2,source.values()))
    b=max(map(pole2,target.values()))
    assert (a,b)==(57,72)
    # Averaging the reference section by the Spin centre makes every
    # composed Laurent monomial even in t. Hence the floor is sufficient.
    pole=(a+b)//2
    assert pole==64 and a+b==129
    coords = [{"linear_form":[-1]+[int(i==j) for i in range(1,11)]}
              for j in range(1,11)]
    for z in coords:
        s=z["linear_form"]
        assert -s[0]**2+sum(x*x for x in s[1:])==0
        assert sum(s)==0
    # Set p_j=l_j+y, p_0=y. Then q=9 y^2+2 y sum(l_j)+sum(l_j^2),
    # monic up to a rational unit, so quotienting by l_j^64 leaves
    # basis 1,y over the truncated independent l_j ring.
    common_line_q=-1+len(coords)
    assert common_line_q==9
    highest=1+len(coords)*(pole-1)
    assert highest==631
    return {
        "pole_data_a_shear_and_t_boost":{"PBW_exterior":pbw,"source":source,"ambient_curvatures":target},
        "unaveraged_composed_pole_upper_bound_in_a":str(Fraction(a+b,2)),
        "reference_section_averaging":"parity of the Spin centre makes the Laurent entries even in t",
        "descent_pole_order_at_most":pole,
        "null_chart_forms":coords,"null_chart_common_line_quadratic_coefficient":common_line_q,
        "top_degree_modulo_chart_powers":highest,
        "physical_image_vertex_defect_annihilated_by_momentum_ideal_power":highest+1,
    }


def verify(root):
    base=root/"physical-dual-typed-first-local-gauge-20261119"
    cl=root/"physical-fk-pure-primitive-source-20261119"/"null-clifford-section-complete-fixture.json"
    physical=root/"physical-fk-unchanged-descendant-prolongation-20261119"/"reduced-null-physical-module-verification-v2.json"
    lift=base/"frozen-full-null-physical-lift-typed-20261119.json"
    equiv=base/"frozen-null-equivariant-split.json"
    L=json.loads(lift.read_bytes())
    assert L["input_sha256"]["clifford"]==sha(cl)
    assert L["input_sha256"]["verified"]==sha(physical)
    for k in ("A3_and_Rarita_top_outputs_exact_physical_classes",
              "metric_top_matches_physical","closed_primitive_curvature_zero_by_physical_descendant_identity"):
        assert L[k]
    assert json.loads(physical.read_bytes())["physical_ranks_h_A_psi_and_joint_boson"]==[44,84,128,128]
    assert json.loads(equiv.read_bytes())["sharp_equivariant_section_minimum_threeform_image_dimension"]==6400
    return {
        "schema":"11d-frozen-null-polynomial-lift-chart-bound-v1",
        "scope":"Exact null cone, selected physical curvature target without hooks, finite pole bound. This does not assert that the vertex defect is nonzero or compute its exact length.",
        "input_sha256":{str(p.relative_to(root)):sha(p) for p in (cl,physical,lift,equiv)},
        "reference_chart_clifford_controls":check_clifford_chart(json.loads(cl.read_bytes())),
        **denominator_bound(),
    }


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("results",type=Path)
    p.add_argument("--output",type=Path)
    args=p.parse_args()
    result=json.dumps(verify(args.results),indent=2,sort_keys=True)+"\n"
    if args.output:
        args.output.write_text(result)
    else:
        print(result,end="")
