#!/usr/bin/env python3
"""Scalar ordinary-type Ward factors from the two primitive null filtrations."""
from argparse import ArgumentParser
from functools import lru_cache
from itertools import product
import json
from pathlib import Path

import numpy as np

from p05_full32_rest_forward import sha
from p05_full32_scalar_normal_pair import product as word_product


def orientation_and_84(root):
    lp=json.loads((root/"docs/11d-offshell-work/P00/legacy-layouts.json").read_text())["formats"]["H1760MJ1"]
    path=root/lp["path"]
    assert sha(path)==lp["sha256"]
    g=np.fromfile(path,dtype="i1",count=11*32*32,offset=16392).astype(np.int64).reshape(11,32,32)
    I=np.eye(32,dtype=np.int64)
    T=g[0]@g[1]
    e,seen=[],set()
    for i in range(32):
        if i in seen:
            continue
        j=int(np.flatnonzero(T[:,i])[0])
        seen.update((i,j))
        if i==j and T[i,i]<0:
            continue
        e.append(I[:,i] if i==j else I[:,i]+T[:,i])
    F=g[0]@np.stack(e,axis=1)
    assert np.array_equal(T@F,-F)
    h=[g[i]@g[i+1] for i in (2,4,6,8)]
    assert all(np.array_equal(H@F@(F.T@F),F@(F.T@H@F)) for H in h)
    # The skew generator has all distinct nonzero frequencies. Positive
    # frequencies select complex Fock creation weights with last sign plus.
    c=(1,2,4,8)
    L=sum(a*H for a,H in zip(c,h))
    S=F.T@L@F
    assert np.array_equal(S,-S.T)
    @lru_cache(None)
    def pf(mask):
        if mask==0:
            return 1
        first=(mask&-mask).bit_length()-1
        tail=mask^(1<<first)
        ans=0
        for n,j in enumerate(i for i in range(16) if tail>>i&1):
            ans+=(-1)**n*int(S[first,j])*pf(tail^(1<<j))
        return ans
    p=pf((1<<16)-1)
    assert p!=0
    torus_orientation=1 if p>0 else -1
    # Check the simultaneous charge weights via the archived Clifford planes.
    weights=list(product((-1,1),repeat=4))
    for w in weights:
        P=np.eye(32)
        for s,H in zip(w,h):
            P=(I-1j*s*H)@P
        assert np.trace(F.T@P@F@np.diag(1/(F.T@F).diagonal()))==16
    chosen=[w for w in weights if sum(x*y for x,y in zip(w,c))>0]
    assert len(chosen)==8
    shift=tuple(sum(w[j] for w in chosen)//2 for j in range(4))
    assert all(sum(w[j] for w in chosen)==2*shift[j] for j in range(4))
    target=(2,2,2,0)
    masks=[]
    for mask in range(256):
        v=tuple(sum(w[j] for i,w in enumerate(chosen) if mask>>i&1)-shift[j] for j in range(4))
        if v==target:
            masks.append(mask)
    assert len(masks)==1
    # A rotation-compatible pair (u,L u / positive frequency) has
    # Pfaffian entry -frequency; eight planes give positive total sign.
    # In this order Spin(16) volume = i^8*(-1)^occupied.
    occ=masks[0].bit_count()
    sigma=torus_orientation*(-1)**occ
    assert sigma==1
    return dict(gamma=lp["sha256"],spectator_skew_pfaffian=p,torus_orientation=torus_orientation,
                highest_84_weight_doubled=target,highest_84_occupation_mask=masks[0],
                highest_84_torus_occupation=occ,spectator_84_volume_eigenvalue=sigma)


def build(root):
    p05=root/"docs/11d-offshell-work/P05"
    files={k:p05/v for k,v in {
        "filtration":"p05_full32_scalar_physical_filtration-20261203.json",
        "normal_pair":"p05_full32_scalar_normal_pair-20261203.json",
        "slots":"p05_full32_scalar_null_channels-20261203.json",
    }.items()}
    hashes={k:sha(p) for k,p in files.items()}
    filt,pair,slots=(json.loads(p.read_text()) for p in files.values())
    assert filt["ambient_slot_sha"]==hashes["slots"]
    assert filt["trait_theta_degrees"]==[2,3] and filt["expected_ordinary_type_multiplicity"]==2
    assert filt["trace_rank_and_augmented"]==[[0,16,16],[1,16,16],[2,16,17],[3,16,17]]
    assert slots["counts_by_degree_0_to_16"][:4]==[[0,0,0],[0,0,0],[0,1,0],[0,0,1]]
    assert pair["Berezin_transport_determinant_order_in_s"]==32
    assert pair["adapted_basis_orientation_in_archive"]==1
    phase=orientation_and_84(root)
    sigma=phase["spectator_84_volume_eigenvalue"]
    V=((1<<16)-1)<<16
    for mask in range(1<<16):
        word=mask<<16
        u,c=word_product(V,word)
        v,d=word_product(word,V)
        assert u==v and c*d==(-1)**mask.bit_count()
    r2,r3=filt["trait_theta_degrees"]
    t2,t3=[32-4*r for r in (r2,r3)]
    assert [t3,t2]==[20,24] and [t3//4,t2//4]==[5,6]
    return {
        "schema":"p05-full32-scalar-ordinary-Ward-factors-v1",
        "scope":"Ordinary-type active Clifford and Spin(9) isotypic block on the fixed saturated trait; same fixed Berezin scalar; no auxiliary or gauge conclusion.",
        "input_sha256":hashes,
        "spectator_phase":phase,
        "relative_degree14_PBW_sign_in_radical_degree_r":"(-1)^r",
        "positive_primitive_scaling_powers_of_s":[-2*r2,-2*r3],
        "opposite_primitive_scaling_powers_of_s":[-2*r2,-2*r3],
        "paired_diagonal_units_in_degree_2_then_3":[sigma,-sigma],
        "paired_diagonal_orders_in_degree_2_then_3":[t2,t3],
        "smith_orders_in_s":[t3,t2],
        "smith_orders_in_s_fourth":[t3//4,t2//4],
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[2])
    print(json.dumps(build(p.parse_args().root),indent=2,sort_keys=True))
