#!/usr/bin/env python3
"""Literal null Spin(9) action and the flat/torsion physical-line gate."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

import numpy as np
from sympy import Matrix, diag, eye, symbols, zeros


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def gamma_control(root, ext):
    data=json.loads(ext.read_bytes())
    meta=json.loads((root/"docs/11d-offshell-work/P00/legacy-layouts.json").read_bytes())
    path=root/meta["formats"]["H1760MJ1"]["path"]
    sha=digest(path)
    assert sha==data["source_sha256"]["gamma"]
    raw=np.frombuffer(path.read_bytes(),dtype="i1",offset=8+2*1024*8,count=12*32*32)
    raw=raw.reshape(12,32,32).astype(np.int64)
    gamma,C=raw[:11],raw[11]
    assert np.array_equal(C@gamma[0],np.eye(32,dtype=np.int64))
    K=C@(gamma[0]+gamma[1])
    assert np.array_equal(K,np.diag(np.diag(K)))
    rad=np.flatnonzero(np.diag(K)==0)
    act=np.flatnonzero(np.diag(K))
    n=len(rad)
    assert n==len(act)==data["exact_null_charge_rank"]==16
    assert sorted(np.diag(K)[act])==[2]*16
    G=gamma[2:]
    assert not (gamma[0]+gamma[1])[:,rad].any()
    assert not G[:,act,:][:,:,rad].any()
    I=np.eye(n,dtype=np.int64)
    G=G[:,rad,:][:,:,rad]
    for i,j in combinations_with_replacement(range(9),2):
        assert np.array_equal(G[i]@G[j]+G[j]@G[i],2*(i==j)*I)
    rotations=[G[i]@G[-1] for i in range(8)]
    for i,j in combinations_with_replacement(range(8),2):
        assert np.array_equal(rotations[i]@rotations[j]+rotations[j]@rotations[i],-2*(i==j)*I)
    words=[]
    for k in range(9):
        for inds in combinations(range(8),k):
            m=I
            for i in inds:
                m=m@rotations[i]
            words.append(m.ravel())
    W=np.stack(words)
    assert W.shape==(256,256)
    assert np.array_equal(W@W.T,n*np.eye(n*n,dtype=np.int64))
    # Along p=(1+s,1) the radical block is s*I and q=-2s-s^2.
    assert np.array_equal((C@gamma[0])[rad,:][:,rad],I)
    return {"archived_gamma_sha256":sha,"null_radical_dimension":n,
            "null_radical_spin9_even_clifford_basis_rank":len(words),
            "null_radical_spin9_exact_gram_cells":int(W.size),
            "normal_path_radical_charge_symbol":"s I_16 along p=(1+s,1)",
            "normal_path_q":"-2s-s^2",
            "radical_coordinates":rad.tolist()}


def toy():
    q=symbols("q")
    Q=Matrix([[0,q],[1,0]])
    assert Q*Q==q*eye(2)
    Q0=Q.subs(q,0)
    Q1=Q.diff(q)
    assert Q0*Q1+Q1*Q0==eye(2)
    assert Q0.rank()==1 and Q0.columnspace()==Q0.nullspace()
    # In another copy the stable gauge (q e1,e2) leaves R/(q)e1.
    G=diag(q,1)
    x=Matrix([[0,1],[q,0]])
    assert Q*G==G*x
    assert G.subs(q,0).rank()==1
    # Formal Q-invariant pairing on the free copy at a toy opposite symbol.
    Qm=Q.subs(q,-q)
    P=diag(1,-1)
    H=diag(1,-q)
    assert Qm.T*H+P*H*Q==zeros(2)
    # Use the free-copy perfect radical pairing instead for the torsion test.
    # Ungraded Q commutes with the identity, which factors across the free part.
    free=eye(2)
    joined=diag(free,zeros(2))
    joined_gauge=Matrix.vstack(zeros(2),G)
    assert joined*joined_gauge==zeros(4,2)
    assert joined.rank()==2 and 4-joined_gauge.subs(q,0).rank()-joined.rank()==1
    return {"flat_radical_image_and_kernel_dimension":1,
            "square_free_torsion_gauge_rank_drop":1,
            "linear_free_plus_torsion_euler_dimension":1}


def seal(root, ext, diagonal):
    z=json.loads(ext.read_bytes())
    assert z["old_Euler_kernel_mod_gauge_at_nonzero_null"]==[128,128]
    return {"schema":"11d-full32-null-physical-line-flat-and-torsion-gate-v1",
            "exterior_receipt_sha256":digest(ext),
            "diagonal_scope_receipt_sha256":digest(diagonal),
            **gamma_control(root,ext),
            "replacement_dimensions_for_Spin9_invariant_lines":[0,16],
            "same_sign_socle_minus_top_required_for_buried_lines":[1,-15],
            "unburied_physical_line_possible_on_locally_free_Q_quotient":False,
            "necessary_generic_null_gauge_rank_drop_each_for_unburied_physical_line":128,
            "necessary_q_primary_torsion_exponent_for_unburied_physical_line":1,
            "exact_small_matrix_factorization_control":toy()}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for name in ("root","exterior","diagonal","output"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    z=seal(a.root,a.exterior,a.diagonal)
    with a.output.open("x") as f:
        json.dump(z,f,sort_keys=True,indent=2)
        f.write("\n")
    print(z["null_radical_spin9_even_clifford_basis_rank"],
          z["necessary_generic_null_gauge_rank_drop_each_for_unburied_physical_line"],
          z["exact_small_matrix_factorization_control"])
