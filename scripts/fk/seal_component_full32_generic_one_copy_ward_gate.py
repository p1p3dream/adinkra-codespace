#!/usr/bin/env python3
"""Compact signed real Clifford and formal Ward controls for one-copy line rigidity."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from sympy import Matrix, Symbol, diag, eye, simplify, zeros


def sign(a,b):
    return (-1)**sum(((1<<j)-1 & b).bit_count() for j in range(8) if (a>>j)&1)


def real_eight():
    cols=[1+(i<<1) for i in range(8)]
    rows=[sum(((c>>j)&1)<<a for a,c in enumerate(cols)) for j in range(4)]
    mirror={0:1}
    for w in rows:
        assert w.bit_count()%4==0
        mirror.update({v^w:g*sign(v,w) for v,g in mirror.items()})
    assert len(mirror)==16
    reps={}
    for w in range(256):
        syn=sum(((w&r).bit_count()&1)<<j for j,r in enumerate(rows))
        reps.setdefault(syn,w)
    assert len(reps)==16
    Q=[]
    for a,c in enumerate(cols):
        m=np.zeros((16,16),dtype=np.int64)
        for v in range(16):
            target=v^c
            w=(1<<a)^reps[v]^reps[target]
            m[target,v]=sign(1<<a,reps[v])*sign(reps[target],w)*mirror[w]
        Q.append(m)
    return Q


def control():
    q=real_eight()
    t=Symbol("t")
    parity=np.array([(-1)**(i&1) for i in range(16)])
    P=diag(*parity.tolist())
    tests=[]
    for label,sg in (("usual",1),("reversed", -1)):
        p=P*sg
        qstd=[Matrix(a.tolist())*diag(*[t if x==sg else 1 for x in parity]) for a in q]
        K=diag(*[t*t if x==sg else t for x in parity])
        assert (K.subs(t,-t).T-p*K).applyfunc(simplify)==zeros(16)
        assert all((a.subs(t,-t).T*K+p*K*a).applyfunc(simplify)==zeros(16) for a in qstd)
        gamma=[np.array(a.subs(t,2).tolist(),dtype=np.int64) for a in qstd]
        words=[]
        for k in range(9):
            for inds in combinations(range(8),k):
                a=np.eye(16,dtype=np.int64)
                for i in inds:
                    a=a@gamma[i]
                words.append(a)
        A=np.stack([a.ravel() for a in words])
        B=np.stack([a.T.ravel() for a in words])
        tr=A@B.T
        assert len(words)==256 and np.array_equal(tr,np.diag(np.diag(tr)))
        assert np.all(np.diag(tr)!=0)
        # An even non-unimodular change, preserving formal, not equal-momentum, transpose.
        U=diag(t,*([1]*15))
        h=1+t*t
        qnew=[U*a*U.inv() for a in qstd]
        Knew=U.subs(t,-t).inv().T*K*h*U.inv()
        assert all((a.subs(t,-t).T*Knew+p*Knew*a).applyfunc(simplify)==zeros(16) for a in qnew)
        pulled=U.subs(t,-t).T*Knew*U
        assert (K.inv()*pulled-h*eye(16)).applyfunc(simplify)==zeros(16)
        tests.append({"grading":label,"nonzero_orthogonal_Clifford_words":len(words),
                      "formal_Ward_change_returns_common_scalar":"t**2 + 1"})
    return tests


def seal(pair,schur):
    p=json.loads(pair.read_bytes())
    s=json.loads(schur.read_bytes())
    assert s["old_even_and_odd_inertias"]==[[174,1,0],[288,32,0]]
    assert p["schema"].startswith("11d-")
    return {"schema":"11d-generic-single-copy-real-timelike-Ward-Schur-obstruction-v1",
            "source_sha256":{"paired_primary":sha256(pair.read_bytes()).hexdigest(),
                             "definite_Schur_gate":sha256(schur.read_bytes()).hexdigest()},
            "generic_center":"R(t)","generic_Clifford_matrix_size":65536,
            "every_minimal_generic_real_action_is_common_scalar_formal_pullback":True,
            "authenticate_old_effective_jets_in_single_real_copy":False,
            "old_even_and_odd_inertias":s["old_even_and_odd_inertias"],
            "small_real_eight_charge_controls":control()}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("pair",type=Path)
    p.add_argument("schur",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    z=seal(a.pair,a.schur)
    with a.output.open("x") as f:
        json.dump(z,f,sort_keys=True,indent=2)
        f.write("\n")
    print(z["small_real_eight_charge_controls"])
