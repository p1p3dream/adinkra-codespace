#!/usr/bin/env python3
"""Regularity and nullity of all descended opposite-paired two-copy scalar forms."""
from argparse import ArgumentParser
from collections import Counter
from itertools import permutations, product
import json
from pathlib import Path

import numpy as np

from p05_full32_rest_forward import sha


def spectator():
    # Positive-frequency weights for the transverse (1,2,4,8) torus
    # generator pinned in the ordinary Ward receipt. Its Pfaffian is positive.
    sw=[w for w in product((-1,1),repeat=4) if w[-1]==1]
    shift=tuple(sum(w[j] for w in sw)//2 for j in range(4))
    C=[Counter(),Counter()]
    for m in range(256):
        weight=tuple(sum(w[j] for i,w in enumerate(sw) if m>>i&1)-shift[j] for j in range(4))
        C[m.bit_count()%2][weight]+=1
    rho=(7,5,3,1)
    W=[]
    for p in permutations(range(4)):
        sg=(-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))
        for f in product((-1,1),repeat=4):
            W.append((tuple(rho[i]-f[i]*rho[p[i]] for i in range(4)),sg*(-1)**f.count(-1)))
    hits=[]
    for x in ((4,0,0,0),(2,2,2,0),(3,1,1,1)):
        hits.append([sum(s*A[tuple(a+b for a,b in zip(x,v))] for v,s in W) for A in C])
    assert hits==[[1,0],[1,0],[0,1]] and sum(44*i+84*j+128*k for i,j,k in zip(*hits))==256
    return hits


def build(root):
    p05=root/"docs/11d-offshell-work/P05"
    files={k:p05/v for k,v in {
        "ordinary_ward":"p05_full32_scalar_ordinary_ward-20261203.json",
        "trait_depth":"p05_full32_scalar_trait_degree_bound-20261203.json",
        "scaled_null_floor":"p05_full32_scalar_scaled_null_floor-20261203.json",
        "opposite_ward":"p05_full32_scalar_opposite_ward-20261203.json",
    }.items()}
    hashes={k:sha(p) for k,p in files.items()}
    old,depth,floor,opp=(json.loads(p.read_text()) for p in files.values())
    assert old["spectator_phase"]["torus_orientation"]==1
    assert floor["input_sha256"]["trait_degree_bound"]==hashes["trait_depth"]
    assert depth["max_theta_degree"]==3
    X=np.array([[0,1],[1,0]])
    Z=np.diag([1,-1])
    I=np.eye(2,dtype=np.int64)
    assert [X.tolist(),X.tolist()]==[
        opp["normalized_round_trip"]["normalizer_on_right_120_copies"],
        opp["normalized_round_trip"]["chosen_real_split_multiplicity_form_complex"],
    ]
    assert np.array_equal(X@I@X,I) and np.array_equal(X@X@X,X) and np.array_equal(X@Z@X,-Z)
    S=1j*Z
    assert np.array_equal(X@S.conj()@X,S) and np.array_equal(S.T,S)
    H=np.array([[1,1],[1,-1]],dtype=np.int64)
    assert np.array_equal(H.T@X@H,2*Z)
    assert np.array_equal(H.T@S@H,2j*X)
    phases=spectator()
    # For the positive right 84 and negative spectator 128, the + swap
    # eigenbranch has only odd radical terms. Its degree-one ceiling is
    # (256 spectator rows)*(16 radical axes) per active simple.
    plus_odd=84*128
    grade1_cap=256*16
    plus3_min=plus_odd-grade1_cap
    assert plus3_min==6656
    # Both a+b and a-b are checked at degree 3. The off diagonal c is
    # checked between primitive degrees 2 and 3 on the ordinary block.
    vdiag=-(32-2*(3+3))
    voff=-(32-2*(2+3))
    assert old["paired_diagonal_orders_in_degree_2_then_3"]==[24,20]
    assert (vdiag,voff)==(-20,-22)
    diag=[32+vdiag-2*(r+k) if (r+k)%2==0 else None for r in range(4) for k in range(4)]
    off=[32+voff-2*(r+k) if (r+k)%2 else None for r in range(4) for k in range(4)]
    assert min(v for v in diag if v is not None)==min(v for v in off if v is not None)==0
    comb=[min(v for v in pair if v is not None) for pair in zip(diag,off)]
    assert [min(comb[4*r:4*r+4]) for r in range(4)]==[4,4,0,0]
    dims=depth["theta_layer_dimensions"]
    forced_nonordinary=sum(dims[:2])//2
    assert forced_nonordinary==557056  # no ordinary trivial spectator in grades 0,1
    # A physical ordinary kernel needs the constant off-diagonal to vanish.
    # By s -> i s descent the next allowed c exponent is -18.
    voff_phys=voff+4
    off_phys=[32+voff_phys-2*(r+k) if (r+k)%2 else None for r in range(4) for k in range(4)]
    comb_phys=[min(v for v in pair if v is not None) for pair in zip(diag,off_phys)]
    assert [min(comb_phys[4*r:4*r+4]) for r in range(4)]==[8,4,4,0]
    assert sum(dims[:3])//2==floor["zero_Euler_row_spaces_per_parity_at_least"]
    return {
        "schema":"p05-full32-scalar-ward-family-obstruction-v1",
        "scope":"Whole unchanged 2x120 saturated scalar trait, all descended opposite-Ward forms generically nondegenerate; no assertion outside this presentation.",
        "input_sha256":hashes,
        "family_in_complex_degree_coordinates":"a I+b X+i c diag(1,-1), real a,b,c",
        "spectator_44_84_128_by_volume_parity":phases,
        "plus_swap_grade3_multiplicity_minimum_per_active_simple":plus3_min,
        "necessary_and_sufficient_regular_trait_orders_in_s":{"a+b":vdiag,"a-b":vdiag,"c":voff},
        "s_to_is_exponent_classes_mod_4":{"a":0,"b":0,"c":2},
        "row_order_floor_by_grade":[min(comb[4*r:4*r+4]) for r in range(4)],
        "unconditional_nonordinary_nullity_floor_per_parity":forced_nonordinary,
        "ordinary_null_wave_requires_c_order_in_s_at_least":voff_phys,
        "physical_ordinary_pass_nonordinary_nullity_floor_per_parity":floor["nonordinary_zero_Euler_row_spaces_per_parity_at_least"],
        "physical_ordinary_pass_row_order_floor_by_grade":[min(comb_phys[4*r:4*r+4]) for r in range(4)],
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[2])
    print(json.dumps(build(p.parse_args().root),indent=2,sort_keys=True))
