#!/usr/bin/env python3
"""Exact controls for the real/Spin(9) two-radical elementary-index obstruction."""
from argparse import ArgumentParser
import json
from pathlib import Path

import numpy as np
from sympy import Matrix, Symbol, I, diag, eye, simplify, zeros

from p05_full32_rest_forward import sha


def rank_control():
    d=Symbol("delta",real=True)
    Q=[]
    for j in range(2):
        q=zeros(4)
        for m in range(4):
            bit=1<<j
            q[m^bit,m]=(-1)**((m&(bit-1)).bit_count())*(1 if m&bit else d)
        Q.append(q)
    assert [q*q for q in Q]==[d*eye(4)]*2 and Q[0]*Q[1]+Q[1]*Q[0]==zeros(4)
    def relrank(qq,U):
        q=[(U.inv()*a*U).applyfunc(simplify) for a in qq]
        assert all(all(v.is_polynomial(d) for v in a) for a in q)
        return [(qq[0]*qq[1]).subs(d,0).rank(),(q[0]*q[1]).subs(d,0).rank()]
    shrink_top=relrank(Q,diag(1,1,1,d))
    enlarge_bottom=relrank(Q,diag(1/d,1,1,1))
    assert shrink_top==enlarge_bottom==[1,0]
    C=[Matrix([[0,d],[1,0]]),Matrix([[0,I*d],[-I,0]])]
    assert [q*q for q in C]==[d*eye(2)]*2 and C[0]*C[1]+C[1]*C[0]==zeros(2)
    complex_equal=relrank(C,diag(d,1))
    assert complex_equal==[0,0]
    return {
        "real_regular_to_weighted_top_pair_ranks":shrink_top,
        "real_enlarged_bottom_to_regular_pair_ranks":list(reversed(enlarge_bottom)),
        "complex_two_generator_no_real_structure_no_Spin9_pair_ranks":complex_equal,
    }


def spin9(root):
    layout=json.loads((root/"docs/11d-offshell-work/P00/legacy-layouts.json").read_text())["formats"]["H1760MJ1"]
    p=root/layout["path"]
    assert sha(p)==layout["sha256"]
    g=np.fromfile(p,dtype="i1",count=11*32*32,offset=16392).astype(np.int64).reshape(11,32,32)
    t=g[0]@g[1]
    H=g[2]@g[3]@g[4]@g[5]
    ident=np.eye(32,dtype=np.int64)
    assert np.array_equal(H.T,H) and np.array_equal(H@H,ident)
    assert np.array_equal(H@t,t@H)
    assert np.array_equal(t,np.diag(t.diagonal()))
    h=H[np.ix_(t.diagonal()==-1,t.diagonal()==-1)]
    assert h.shape==(16,16) and np.trace(h)==0
    # A real orthogonal plus/minus pair, before any length normalization.
    candidates=[np.eye(16,dtype=np.int64)[:,j] for j in range(16)]
    v=next(x+h@x for x in candidates if (x+h@x).any())
    w=next(x-h@x for x in candidates if (x-h@x).any())
    assert np.array_equal(h@v,v) and np.array_equal(h@w,-w) and v@w==0
    return {
        "gamma_sha256":layout["sha256"],
        "compact_involution":"Gamma_2 Gamma_3 Gamma_4 Gamma_5 on null radical Spin(9) spinor",
        "radical_plus_minus_eigendimensions":[8,8],
        "unnormalized_real_fixed_v":v.tolist(),
        "unnormalized_real_reversed_w":w.tolist(),
    }


def build(root):
    prior=root/"docs/11d-offshell-work/P05/p05_full32_bilateral_single_defect-20261203.json"
    b=json.loads(prior.read_text())
    assert b["radical_product_rank_at_delta_zero_V_L"]==[256,0]
    return {
        "schema":"p05-full32-oblique-elementary-link-pair-rank-v1",
        "scope":"A strict equal-square orthogonal radical pair over the unramified trait after active extraction, elementary colength one. Over C the Spin(9) conclusion requires stable lattices for the compact reversing involution.",
        "input_bilateral_sha256":sha(prior),
        "semilinear_variable":"u=q_v, u^2=delta, q_w=B(u) composed with u->-u",
        "central_relations":["B0^2=0","[B0,B1]=0","B1^2=-1 on ker B0/im B0"],
        "two_word_rank_equality_requires":"nonzero induced ell on B0 homology and ell B1 = alpha ell with alpha^2=-1",
        "real_orthonormal_pair_rank_change":"exactly +1 or -1 for every pair",
        "complex_Spin9_covariant_all_two_word_rank_equality_possible":False,
        "compact_reverse_control":spin9(root),
        "small_rank_controls":rank_control(),
    }


if __name__=="__main__":
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[2])
    print(json.dumps(build(ap.parse_args().root),indent=2,sort_keys=True))
