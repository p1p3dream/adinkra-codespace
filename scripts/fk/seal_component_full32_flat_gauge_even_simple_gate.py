#!/usr/bin/env python3
"""Literal opposite-null boost and normal directional-homotopy controls."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
from sympy import Matrix, Symbol, eye, zeros


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def literal_boost(root, flat):
    prev=json.loads(flat.read_bytes())
    lay=json.loads((root/"docs/11d-offshell-work/P00/legacy-layouts.json").read_bytes())
    p=root/lay["formats"]["H1760MJ1"]["path"]
    assert digest(p)==prev["archived_gamma_sha256"]
    matrices=np.frombuffer(p.read_bytes(),dtype="i1",offset=8+2*1024*8,count=12*32*32)
    matrices=matrices.reshape(12,32,32).astype(np.int64)
    G,C=matrices[:11],matrices[-1]
    I=np.eye(32,dtype=np.int64)
    assert np.array_equal(G[0]@G[0],-I) and np.array_equal(G[1]@G[1],I)
    M=G[0]@G[1]                         # the complex spin lift is i M
    assert np.array_equal(M@M,I)
    signs=np.array([-1,-1]+[1]*9,dtype=np.int64)
    assert np.array_equal(M@G@M,signs[:,None,None]*G)
    assert np.array_equal(-M.T@C@M,C)
    k=C@G
    assert np.array_equal(-M.T@k@M,signs[:,None,None]*k)
    N=prev["radical_coordinates"]
    assert len(N)==16
    assert not ((k[0]+k[1])[:,N]).any()
    assert np.array_equal(k[0][np.ix_(N,N)],np.eye(16,dtype=np.int64))
    return {"source_gamma_sha256":digest(p),"opposite_null_boost_spin_lift":"i Gamma0 Gamma1",
            "literal_vector_conjugation_cells":int(G.size),
            "literal_spin_bilinear_transport_cells":int(k.size),
            "radical_normal_square_on_plus_chart":"s sum(y_i^2)",
            "opposite_chart_normal_square":"-s sum(y_i^2)"}


def small_control(n=4):
    t,s=Symbol("t"),Symbol("s")
    m=1<<n
    w=[1]+[0]*(m-1)                       # Z1 PBW lattice coordinates
    U0=[zeros(m) for _ in range(n)]
    U1=[zeros(m) for _ in range(n)]
    for i,k in product(range(n),range(m)):
        r=k^(1<<i)
        h=((k>>i)&1)+w[k]-w[r]
        assert h in (0,1)
        (U0 if h==0 else U1)[i][r,k]=(-1)**((k&((1<<i)-1)).bit_count())
    d0=U0[0]+t*U0[1]
    d1=U1[0]+t*U1[1]
    assert d0*d0==zeros(m) and d1*d1==zeros(m)
    assert d0*d1+d1*d0==(1+t*t)*eye(m)
    # A constant shear mixing PBW degrees cannot change the normal identity.
    P=eye(m)
    P[3,0]=2
    P[0,3]=1
    d0,d1=(P*x*P.inv() for x in (d0,d1))
    d=d0+s*d1
    assert (d*d-s*(1+t*t)*eye(m)).applyfunc(lambda x:x.expand())==zeros(m)
    return {"radical_generators":n,"normal_anticommutator_exact_cells":m*m,
            "directional_quadric_annihilator":"1+t^2",
            "degree_mixing_change_of_basis_control":True}


def seal(root,unburied,twists):
    assert not json.loads(twists.read_bytes())[
        "one_active_simple_possible_for_finite_twisted_sums_with_equal_torsion_count_at_both_momentum_signs"]
    assert json.loads(unburied.read_bytes())["null_radical_dimension"]==16
    return {"schema":"11d-flat-Lorentz-gauge-directional-even-simple-obstruction-v1",
            "source_sha256":{"unburied_gate":digest(unburied),"twist_gate":digest(twists)},
            "opposite_null_literal_controls":literal_boost(root,unburied),
            "small_general_normal_anticommutator_control":small_control(),
            "complex_active_simple_dimension":256,
            "one_simple_image_ranks_allowed_by_active_intertwining":[0,256],
            "one_simple_image_rank_required_by_Ward_degree_and_length":128,
            "reduced_physical_active_simple_count_must_be_even":True,
            "ordinary_regular_old_readout_torsion_case_excluded":True}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for name in ("root","unburied","twists","output"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    z=seal(a.root,a.unburied,a.twists)
    with a.output.open("x") as f:
        json.dump(z,f,sort_keys=True,indent=2)
        f.write("\n")
    print(z["opposite_null_literal_controls"],z["one_simple_image_rank_required_by_Ward_degree_and_length"])
