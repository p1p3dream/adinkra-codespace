#!/usr/bin/env python3
"""Real one-120 selector, opposite transport descent, and an explicit null pole."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from p05_full32_rest_forward import sha


def build(root):
    p05=root/"docs/11d-offshell-work/P05"
    files={k:p05/v for k,v in {
        "character":"p05_full32_rest_character-20261202.json",
        "isotype":"p05_full32_scalar_isotype-20261203.json",
        "normalizer":"p05_full32_scalar_opposite_ward-20261203.json",
        "normal_trait":"p05_full32_scalar_normal_pair-20261203.json",
    }.items()}
    hashes={k:sha(p) for k,p in files.items()}
    char,iso,normal,trait=(json.loads(p.read_text()) for p in files.values())
    assert iso["character_sha"]==hashes["character"]
    assert normal["input_isotype_sha256"]==hashes["isotype"]
    assert trait["input_sha256"]["opposite_ward"]==hashes["normalizer"]
    assert trait["adapted_basis_orientation_in_archive"]==1
    rho=(8,6,4,2,0)
    spec={}
    for par,block in enumerate(char["full_decomposition"]):
        for w,m,n in block:
            eigen=sum(Q(x*(x+2*y),4) for x,y in zip(w,rho))
            spec.setdefault(eigen,[]).append([par,w,m,n])
    assert spec[21]==[[0,[2,2,2,0,0],2,120]]
    spinors=spec[Q(45,4)]
    assert sorted(spinors)==[[1,[1,1,1,1,-1],1,16],[1,[1,1,1,1,1],1,16]]
    assert sorted(map(Q,iso["casimir_spectrum"]))==sorted(spec)

    X=np.array([[0,1],[1,0]])
    I=np.eye(2,dtype=np.int64)
    assert normal["normalized_round_trip"]["normalizer_on_right_120_copies"]==X.tolist()
    assert normal["normalized_round_trip"]["chosen_real_split_multiplicity_form_complex"]==X.tolist()
    p2=[I+X,I-X]  # twice the projectors
    for s,M in zip((1,-1),p2):
        assert np.array_equal(M@M,2*M) and np.trace(M)==2
        assert np.array_equal(X@M.conj()@X,M)
        assert np.array_equal(X@M@X,M)
        assert np.array_equal(M.T@X,X@M)
        assert np.array_equal(X@M,s*M)
    assert not (p2[0]@p2[1]).any()
    # (1,i;1,-i) is sqrt(2) times the change to the real fixed frame.
    u=np.array([[1,1j],[1,-1j]])
    assert np.array_equal(X@u.conj(),u)
    assert np.array_equal(u.conj().T@X@u,2*np.diag([1,-1]))
    # Fourth-root changes pair with the actual spin lift. At -t raw
    # theta transport has (-i)^k, so i^k from uniform dilation cancels.
    for k in range(33):
        assert (1j)**k*(-1j)**k==1
        assert ((-1j)**k*(-1j)**k)==(-1)**k

    signs=[(-1 if 0 in I else 1) for I in combinations(range(10),3)]
    assert [signs.count(1),signs.count(-1)]==normal["clifford_phase_pin"]["natural_reflection_signature_on_120"]
    tr_tau=sum(signs)
    assert tr_tau==48
    # Tr(S_f P_+) on the right = Tr(tau on 120), while Tr(S_f P_16pair)=0
    # because the normalizer exchanges the two inequivalent chiral spinors.
    # Normalize raw scalar PBW coefficient extraction by the full spinor dim.
    entry=Q(tr_tau,65536)
    assert entry==Q(3,4096)
    assert trait["theta_weights_active_radical"]==[0,2]
    radical_volume_weight=16*2
    assert radical_volume_weight==32
    return {
        "schema":"p05-full32-scalar-real-one120-selector-v1",
        "scope":"Real rational nonnull selector, opposite-time compatible. Exact pole for this raw scalar projector, not a regular image-lattice or physical-action result.",
        "input_sha256":hashes,
        "right_120_casimir_eigenvalue":21,
        "negative_pair_casimir_eigenvalue":"45/4",
        "right_120_positive_selector":"P21*(I+X)/2 in the pinned normalized reference, then covariant transport",
        "real_fixed_copy_matrix_plus":[[1,0],[0,0]],
        "right_120_selector_rank":120,
        "negative_conjugate_pair_rank":32,
        "selected_joint_parity_dimensions":[152*32768]*2,
        "fourth_root_descent":"rho -> i rho pairs with the opposite spin lift; residual T commutes with selector. rho -> -rho is parity.",
        "rest_top_radical_to_empty_entry_positive_selection":str(entry),
        "rest_top_radical_to_empty_entry_negative_selection":str(-entry),
        "spinor_pair_contribution_to_same_entry":0,
        "trait_exact_pole_order_in_s":radical_volume_weight,
        "trait_exact_pole_order_in_delta":radical_volume_weight//4,
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[2])
    print(json.dumps(build(p.parse_args().root),indent=2,sort_keys=True))
