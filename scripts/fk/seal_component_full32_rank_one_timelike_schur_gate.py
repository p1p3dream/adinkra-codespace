#!/usr/bin/env python3
"""Small exact formal-adjoint controls for the definite-valise Schur obstruction."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

from sympy import Matrix, Rational, Symbol, diag, eye, simplify, zeros


def control():
    t=Symbol("t")
    G=eye(2)
    P=Matrix([[1,1],[0,0]])
    A=G-P
    assert P*P==P and P.T!=P
    D=A+t*P
    V=A+P/t
    assert (D*V-eye(2)).applyfunc(simplify)==zeros(2)
    formal=(V.subs(t,-t).T*(t*t*G)*V).applyfunc(simplify)
    split=t*t*A.T*G*A+t*(A.T*G*P-P.T*G*A)-P.T*G*P
    assert (formal-split).applyfunc(simplify)==zeros(2)
    assert formal.subs(t,0)==-P.T*G*P
    assert (formal.subs(t,-t).T-formal).applyfunc(simplify)==zeros(2)

    K=diag(t*t,-1)
    H=Matrix([[1,t],[1,t*t]])
    Knew=(H.subs(t,-t).T*K*H).applyfunc(simplify)
    assert Knew[1,1]==-2*t**4
    Z=simplify(-Knew[1,0]/Knew[1,1])
    x=Matrix([1,Z])
    assert (Knew*x)[1].simplify()==0
    E=(x.subs(t,-t).T*Knew*x)[0].simplify()
    assert E==(t*t-1)/2
    Phi=(diag(1,1/t)*H*x).applyfunc(simplify)
    assert ((t*t*Phi.subs(t,-t).T*Phi)[0]-E).simplify()==0
    assert (t*Phi).limit(t,0)==Matrix([Rational(-1,2),Rational(1,2)])
    # The exact values above are rationals, not floating arithmetic:
    return {"nonorthogonal_rank_one_formal_constant":formal.subs(t,0).tolist(),
            "singular_auxiliary_order":4,"singular_stationary_pullback":str(E),
            "even_endpoint_inertia_example":[1,1],
            "even_endpoint_does_not_determine_required_leading_jet":True}


def seal(witt):
    raw=witt.read_bytes()
    r=json.loads(raw)
    b=r["old_bosonic_quotient"]["kinetic_inertia"]
    f=r["old_fermionic_quotient"]["kinetic_inertia"]
    assert b==[174,1,0] and f==[288,32,0]
    return {"schema":"11d-rank-one-timelike-definite-Schur-jet-obstruction-v1",
            "witt_source_sha256":sha256(raw).hexdigest(),
            "old_even_and_odd_inertias":[b,f],
            "scope":"real single definite valise pullback, arbitrary meromorphic coordinate and stationary lifts with exact old retained coordinates",
            "regular_expected_order_leading_jet_must_be_semidefinite":True,
            "rank_one_shift_reproduces_both_old_leading_jets":False,
            "small_exact_formal_adjoint_controls":control()}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("witt",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    z=seal(a.witt)
    with a.output.open("x") as f:
        json.dump(z,f,sort_keys=True,indent=2,default=str)
        f.write("\n")
    print(z["old_even_and_odd_inertias"],z["small_exact_formal_adjoint_controls"])
