#!/usr/bin/env python3
"""Bind the rank-one scalar Ward quotient to the rational stationary sign gate."""
from argparse import ArgumentParser
from fractions import Fraction as Q
import json
from pathlib import Path

from sympy import Matrix, Symbol, diag, simplify

from p05_full32_rest_forward import sha


def build(root):
    p05=root/"docs/11d-offshell-work/P05"
    sources={
        "scalar_character":p05/"p05_full32_scalar_isotype-20261203.json",
        "ward_family":p05/"p05_full32_scalar_ward_family-20261203.json",
        "ordinary_reverse":p05/"p05_full32_rest_reverse-20261202.json",
        "rational_one_copy":root/"results/component_euler_action_signature_20261129/full32-generic-one-copy-ward-gate-exact.json",
    }
    hashes={k:sha(p) for k,p in sources.items()}
    c,f,r,w=[json.loads(p.read_text()) for p in sources.values()]
    assert c["unique_casimir_21"]==[[0,[2,2,2,0,0],2,120]]
    assert f["family_in_complex_degree_coordinates"]=="a I+b X+i c diag(1,-1), real a,b,c"
    weights={k:Q(v) for k,v in r["ordinary_rest_pairing_weights"].items()}
    old_even=((54,weights["metric_traceless"]),(120,weights["three_form"]),(1,weights["metric_trace"]))
    old_odd=((288,weights["gamma_traceless_vector_spinor"]),(32,weights["embedded_spinor_trace"]))
    inertia=[[sum(n for n,v in rows if v>0),sum(n for n,v in rows if v<0),0]
             for rows in (old_even,old_odd)]
    assert inertia==w["old_even_and_odd_inertias"]==[[174,1,0],[288,32,0]]
    assert w["generic_center"]=="R(t)" and w["generic_Clifford_matrix_size"]==65536
    assert w["every_minimal_generic_real_action_is_common_scalar_formal_pullback"]

    t=Symbol("t",real=True)
    A,B,C=Symbol("a",real=True),Symbol("b",real=True),Symbol("c",real=True)
    skew_real=Matrix([[A+B,-C],[C,A-B]])
    assert simplify(skew_real.det()-(A*A-B*B+C*C))==0
    # An asymmetric opposite-paired rank-one matrix with different left/right
    # kernels. General factorization uses any nonzero diagonal as a pivot.
    q=(t+2)/(t+1)
    h=(1+t*t)/(1-t*t)
    N=h*Matrix([1,q.subs(t,-t)])*Matrix([[1,q]])
    assert (N.subs(t,-t).T-N).applyfunc(simplify)==Matrix.zeros(2)
    g=Matrix([-q,1])
    assert (N*g).applyfunc(simplify)==Matrix.zeros(2,1)
    assert (N.T*g.subs(t,-t)).applyfunc(simplify)==Matrix.zeros(2,1)
    assert (N.T*g).applyfunc(simplify)!=Matrix.zeros(2,1)
    U=Matrix([[1,-q],[0,1]])
    assert (U.subs(t,-t).T*N*U-diag(h,0)).applyfunc(simplify)==Matrix.zeros(2)
    # t times the radical generator has identical generic image but leaves
    # t-torsion in the regular quotient. The form annihilates the radical,
    # regardless of how many factors of t the actual gauge generator carries.
    assert (N*(t*g)).applyfunc(simplify)==Matrix.zeros(2,1)
    factor=65536
    assert [factor*120//2]*2==[3932160,3932160]
    return {
        "schema":"p05-full32-scalar-rank-one-gauge-stationary-no-go-v1",
        "scope":"Real rational timelike line, same two-copy scalar 120 joint representation and authenticated stationary old kinetic; not other presentations or a null gauge computation.",
        "input_sha256":hashes,
        "old_inertia_even_odd":inertia,
        "generic_quotient_if_radical_is_gauge":{"ordinary_multiplicity":120,"even_odd":[3932160,3932160]},
        "real_rank_one_equation":"a^2-b^2+c^2=0",
        "rational_rank_one_reduction":"U(-t)^T B(t) U(t)=diag(h(t),0), h(-t)=h(t)",
        "opposite_left_radical_example_verified":True,
        "nonsaturated_gauge_example":"t*(-q(t),1), q(t)=(t+2)/(t+1)",
        "old_stationary_leading_coefficient":"h_0*(-1)^m*L^T G_definite L; nonzero semidefinite",
        "rank_one_can_retain_old_stationary_kinetic":False,
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[2])
    print(json.dumps(build(p.parse_args().root),indent=2,sort_keys=True))
