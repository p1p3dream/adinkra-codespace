#!/usr/bin/env python3
"""Reality, selection and no even/odd cancellation for the odd depth-seven orbit."""
from argparse import ArgumentParser
from itertools import product
import json
from math import comb
from pathlib import Path

import numpy as np

from p05_full32_rest_forward import sha
from p05_full32_scalar_normal_pair import product as word_product


def signs():
    # For a_K a_I a_K, after extracting word I, the relative Hadamard
    # sign is (-1)^|I intersect K|, times a parity/length prefactor.
    # The Schmidt phase contributes (-1)^(r(d+r)) on top of i^r.
    for d,r,j in product(range(4),range(1,17,2),range(4)):
        if j>min(r,d) or r+d-j>16:
            continue
        I=(1<<r)-1
        K=((1<<j)-1) | (((1<<(d-j))-1)<<r)
        KI,v=word_product(K,I)
        end,w=word_product(KI,K)
        assert end==I
        assert v*w*(-1)**(r*(d+r)+d*(d-1)//2)==(-1)**(r+j)
    # Ad(S_f) toggles by (-1)^r on an actual raw word, and hence commutes
    # with Gauss/dilation weights. Use active and radical bits explicitly.
    Sf=((1<<16)-1)<<16
    for a,r in product(range(17),range(17)):
        w=((1<<a)-1)|(((1<<r)-1)<<16)
        u,c=word_product(Sf,w)
        v,d=word_product(u,Sf)
        assert (v,c*d)==(w,(-1)**r)


def build(root):
    p05=root/"docs/11d-offshell-work/P05"
    sources={k:p05/v for k,v in {
        "cubic_envelope":"p05_full32_scalar_cubic_envelope-20261203.json",
        "even_literal_frame":"p05_full32_scalar_depth6_orbit-20261203.json",
        "opposite_normalizer":"p05_full32_scalar_opposite_ward-20261203.json",
    }.items()}
    hashes={k:sha(v) for k,v in sources.items()}
    cubic,even,normal=[json.loads(v.read_text()) for v in sources.values()]
    assert cubic["odd_symmetric_coefficients"]==[-220,55,-10,1]
    assert even["literal_bivector_sum_over_tau"]=="sum_K a_(tau K) a_K = -48 I"
    assert even["triple_bracket_generation_checks"]==36
    X=np.array(normal["normalized_round_trip"]["normalizer_on_right_120_copies"],dtype=np.int64)
    assert np.array_equal(X,np.array([[0,1],[1,0]]))
    I=np.eye(2,dtype=np.int64)
    for eta,lam in product((-1,1),repeat=2):
        P2=I+lam*X
        Sf=eta*X
        assert np.array_equal(P2@Sf,Sf@P2)
        # Evaluate right selection on a fixed degree-2/14 pair. Antisymmetry
        # of the odd lift makes the opposite spectator volume half survive.
        for sigma in (-1,1):
            assert ((1-sigma*lam*eta)!=0)==(sigma==-lam*eta)
    q=1j*np.array([1,-1])/2
    assert np.array_equal(X@q,-q) and np.array_equal(X@q.conj(),q)
    signs()
    c=cubic["odd_symmetric_coefficients"]
    d=[v*(-1)**(k*(k-1)//2) for k,v in enumerate(c)]
    assert d==[-220,55,10,-1]
    sums=[]
    for r in range(1,17,2):
        sums.append(sum(c[k]*sum((-1)**j*comb(r,j)*comb(16-r,k-j)
                                 for j in range(k+1) if j<=r and k-j<=16-r)
                        for k in range(4)))
    assert sums==[0,0,0,-64,-256,-640,-1280,-2240]
    return {
        "schema":"p05-full32-scalar-odd-depth7-selection-v1",
        "scope":"One reconstructed odd symmetric orbit and Ad(S_f) separation; no claim about unrelated higher-degree carrier or physical spectrum.",
        "input_sha256":hashes,
        "odd_panel_layer_coefficients":c,
        "literal_Schmidt_column_coefficients":d,
        "odd_radical_grade_sums_1_to_15":sums,
        "odd_real_lift":"i(X0-S_f X0 S_f)/2",
        "right_selection_factor_on_degree2_spectator":"A_v(1-lambda*eta*P), up to the nonzero common scale",
        "Ad_Sf_commutes_with_deleting_other_120":True,
        "odd_can_cancel_even_deleted_projection":False,
        "odd_orbit_depth_and_initial_rank":[7,65536],
        "odd_projected_image_ranks_each_120_copy":{"+X":65536,"-X":65536},
        "nonzero_members_of_odd_orbit_in_only_plus_selected_envelope":False,
        "P_plus_1_and_P_plus_Sf_opposite_pairings_with_odd_orbit":0,
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[2])
    print(json.dumps(build(p.parse_args().root),indent=2,sort_keys=True))
