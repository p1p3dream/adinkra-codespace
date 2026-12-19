#!/usr/bin/env python3
"""Local Smith model for nonsaturated gauge versus ordinary source poles."""
from argparse import ArgumentParser
import json
from pathlib import Path

from sympy import Matrix, Symbol, diag, eye, simplify, zeros

from p05_full32_rest_forward import sha


def control():
    d=Symbol("delta")
    e=eye(4)
    U=e.copy()
    V=e.copy()
    U[3,0]=d
    V[3,0]=2*d
    # One torsion gauge generator (delta^2 or delta^3), one saturated
    # gauge column, and one simple physical kinetic zero in both frames.
    D=diag(0,0,d,1)
    K=V.inv().T*D*U.inv()
    Sp=U[:,:2]
    Sm=V[:,:2]
    Gp=Sp*diag(d**2,1)
    Gm=Sm*diag(d**3,1)
    assert K*Gp==zeros(4,2) and Gm.T*K==zeros(2,4)
    assert K*Sp==zeros(4,2) and Sm.T*K==zeros(2,4)
    assert U.det()==V.det()==1
    assert V.T*K*U==D
    assert K.subs(d,0)==diag(0,0,0,1)
    # A fixed quotient representative can develop a nonzero derivative
    # row. Its primitive saturated lift has an identically zero row.
    assert K.diff(d).subs(d,0)*e[:,0]==-e[:,3]
    H=e[:,[0,2]]  # actual special Euler quotient: torsion and one wave
    assert H.T*K.diff(d).subs(d,0)*H==diag(0,1)
    Jp=U.inv().T[:,2:]  # regular conserved source coordinates
    Jm=V.inv().T[:,2:]
    assert Jp.T*Gp==zeros(2,2) and Jm.T*Gm==zeros(2,2)
    assert Jp.T*Sp==zeros(2,2) and Jm.T*Sm==zeros(2,2)
    assert Gm.subs(d,0).T*e[:,0]==zeros(2,1)
    assert Matrix.hstack(e[:,0],Jm.subs(d,0)).rank()==3
    R=U[:,2:]*diag(1/d,1)*V[:,2:].T
    assert (Jp.T*R*Jm-diag(1/d,1)).applyfunc(simplify)==zeros(2,2)
    assert Gm.T*Sm!=zeros(2,2)
    assert Gm.T*V.inv().T[:,:2]==diag(d**3,1)
    return {
        "gauge_smith_lengths_plus_minus":[[2,0],[3,0]],
        "special_torsion_only_conserved_functionals_per_side":1,
        "special_kernel_dim_torsion_plus_free":[1,1],
        "actual_special_crossing_matrix":[[0,0],[0,1]],
        "conserved_response_diag":["1/delta","1"],
        "source_cokernel_length":1,
        "field_torsion_length_on_plus":2,
        "opposite_dual_gauge_cokernel_length":3,
    }


def build(root):
    p05=root/"docs/11d-offshell-work/P05"
    sources={k:p05/v for k,v in {
        "stable_lattice_parity":"p05_full32_scalar_stable_lattice_parity-20261203.json",
        "ordinary_unramified_smith":"p05_full32_ordinary_unramified_smith-20261203.json",
    }.items()}
    hashes={k:sha(v) for k,v in sources.items()}
    parity,ordinary=[json.loads(v.read_text()) for v in sources.values()]
    assert parity["determinant_parity_veto"]
    assert ordinary["determinant_order_in_delta"]==256 and ordinary["total_elementary_order_histogram"]=={"0":239,"1":256}
    return {
        "schema":"p05-full32-nonsaturated-gauge-conserved-source-v1",
        "scope":"Unramified DVR, free raw fields, regular formally paired K, actual gauge covariance and strict Q on field quotient; source length assumes generically invertible kinetic on free quotient.",
        "input_sha256":hashes,
        "nonsaturated_field_torsion_possible_special_kernel":True,
        "nonsaturated_field_torsion_conserved_source_simple_pole":False,
        "integral_conserved_sources":"Ann_R(im G) = Ann_R(Sat im G) = (free field quotient)^vee",
        "source_length_formula":"length(J_minus / K H_plus) = ord_delta det(K_free) = sum of free kinetic elementary orders",
        "source_determinant_uses_field_torsion_length":False,
        "explicit_local_smith_control":control(),
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[2])
    print(json.dumps(build(p.parse_args().root),indent=2,sort_keys=True))
