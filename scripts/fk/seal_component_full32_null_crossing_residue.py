#!/usr/bin/env python3
"""Exact normal mass-shell pairing of the authenticated ordinary component action."""
from argparse import ArgumentParser
from itertools import combinations_with_replacement
import json
from pathlib import Path

import numpy as np
from sympy import Matrix, Symbol, eye

from seal_component_euler_action_signature import B, D, F, header, sha


def matrices(root, exterior):
    info=json.loads(exterior.read_bytes())
    e=root/"results/component_susy_euler_polynomial_v1/device.json.bin"
    assert sha(e)==info["source_sha256"]["Euler"]
    eo,es=header(e,b"EQSUSYP1","<6IQ4i")
    assert es[7:]==(-2,1,3,-3)
    rawk=np.memmap(e,dtype="<i2",mode="r",offset=eo,shape=(66,B+1,B+1))
    rawE=np.memmap(e,dtype="<i2",mode="r",offset=eo+rawk.nbytes,shape=(D,F,F))
    rows=list(combinations_with_replacement(range(D),2))

    def even(i,j):
        value=rawk[rows.index((i,j)),:B,:B].astype(np.int64)
        # This is -4 times the normalized old K_B, uniformly for all coefficients.
        value[66:]*=2
        return value

    B0=even(0,0)+even(0,1)+even(1,1)
    B1=2*even(0,0)+even(0,1)
    F0=rawE[0].astype(np.int64)+rawE[1].astype(np.int64)
    F1=rawE[0].astype(np.int64)
    z=[]
    for name,K0,K1,rank_K,rank_G in zip(("even","odd"),(B0,F0),(B1,F1),
                                      info["exact_null_kinetic_ranks"],
                                      info["analytic_old_gauge_ranks_at_nonzero_p"]):
        assert np.array_equal(K0,K0.T) and np.array_equal(K1,K1.T)
        A=Matrix(K0.tolist()).to_DM()
        Cp=Matrix(K1.tolist()).to_DM()
        N=A.nullspace()
        m=N.shape[0]
        assert m==A.shape[0]-rank_K
        assert (A*N.transpose()).is_zero_matrix
        crossing=N*Cp*N.transpose()
        assert crossing.rank()==m-rank_G==128
        tangent=N*A*N.transpose()     # rescaling the null momentum only
        assert tangent.is_zero_matrix
        z.append({"sector":name,"raw_kinetic_nullity":m,"actual_gauge_rank":rank_G,
                  "exact_normal_crossing_rank":crossing.rank(),
                  "exact_crossing_radical_dimension":m-crossing.rank(),
                  "wrong_tangent_direction_rank":tangent.rank()})
    return {"ordinary_action_archive_sha256":sha(e),"sector_pairings":z}


def control():
    s=Symbol("s")
    # A regular null generator with varying coordinates, plus a physical simple pole.
    P=eye(3)
    P[0,1]=s
    P[1,2]=2*s
    K=P.T*Matrix.diag(1,s,0)*P
    gauge=P.inv()[:,2]
    K0=K.subs(s,0)
    d=K.diff(s).subs(s,0)
    assert (K*gauge).applyfunc(lambda x:x.expand())==Matrix.zeros(3,1)
    frame=Matrix.hstack(*K0.nullspace())
    assert (frame.T*d*frame).rank()==1
    assert frame.T*d*gauge.subs(s,0)==Matrix.zeros(2,1)
    assert d*gauge.subs(s,0)==-K0*gauge.diff(s).subs(s,0)
    return {"genuine_action_simple_pole_crossing_rank":1,
            "regular_polynomial_null_generator_crossing_rank":0,
            "moving_null_generator_derivative_identity":True}


def seal(root, exterior, flat):
    assert json.loads(flat.read_bytes())["reduced_physical_active_simple_count_must_be_even"]
    return {"schema":"11d-full32-null-K-noether-crossing-residue-gate-v1",
            "source_sha256":{"exterior":sha(exterior),"flat_even_simple":sha(flat)},
            "null_momentum":"e0+e1","normal_curve":"(1+s)e0+e1",
            **matrices(root,exterior),
            "square_free_old_physical_normal_factors_each":128,
            "new_torsion_mode_crossing_rank":0,
            "symbolic_exact_crossing_controls":control()}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for name in ("root","exterior","flat","output"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    z=seal(a.root,a.exterior,a.flat)
    with a.output.open("x") as f:
        json.dump(z,f,sort_keys=True,indent=2)
        f.write("\n")
    print(z["sector_pairings"],z["symbolic_exact_crossing_controls"])
