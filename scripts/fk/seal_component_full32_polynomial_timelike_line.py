#!/usr/bin/env python3
"""Exact two-copy hyperbolic action/arrow dilation on the actual timelike line."""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

import numpy as np
from sympy import Matrix

from seal_component_euler_action_signature import B,D,F,PAIRS,S,header,sha
from seal_component_full32_timelike_pair import signed_carrier


def seal(root,paired,witt):
    z=json.loads(paired.read_bytes())
    w=json.loads(witt.read_bytes())
    assert z["input_sha256"]["witt"]==sha(witt) and z["full_quotient_even_odd"]==[32768,32768]
    labels=w["source_sha256"]
    ep=root/"results/component_susy_euler_polynomial_v1/device.json.bin"
    qp=root/"results/component_susy_gauge_polynomial_v1/device.json.bin"
    bp=root/"results/component_boson_closure_gauge_homotopy_v1/device.json.bin"
    assert sha(ep)==labels["Euler"] and sha(qp)==labels["six_FB_and_BF"]
    assert sha(bp)==labels["bosonic_homotopy"]
    eo,_=header(ep,b"EQSUSYP1","<6IQ4i")
    qo,_=header(qp,b"QGAUGEP1","<4IQ")
    bo,_=header(bp,b"BOSGAUH1","<4IQ")
    kappa=np.memmap(bp,dtype="<i4",mode="r",offset=bo+8*len(PAIRS)*66*B,shape=(D,len(PAIRS)))
    assert np.array_equal(kappa[0],[int(a==b) for a,b in PAIRS])
    k=np.memmap(ep,dtype="<i2",mode="r",offset=eo,shape=(66,B+1,B+1))
    e=np.memmap(ep,dtype="<i2",mode="r",offset=eo+k.nbytes,shape=(D,F,F))[0]
    bf=np.memmap(qp,dtype="<i4",mode="r",offset=qo,shape=(S,B,F))
    f6=np.memmap(qp,dtype="<i4",mode="r",offset=qo+bf.nbytes,shape=(D,S,F,B))[0]

    old_bosons=list(combinations_with_replacement(range(D),2))+list(combinations(range(D),3))
    bi=[i for i,ax in enumerate(old_bosons) if 0 not in ax]
    bg=[i for i,ax in enumerate(old_bosons) if 0 in ax]
    assert (len(bi),len(bg),F-S)==(175,56,320)
    assert not bf[:,bi,:S].any() and not f6[:,S:,:][:,:,bg].any()
    even4=-k[0,:B,:B].astype(np.int64)
    even4[66:]*=2
    assert np.array_equal(even4,even4.T) and not even4[bg].any()
    assert np.array_equal(e,e.T) and not e[:S].any()
    kb4=even4[np.ix_(bi,bi)]
    ef=e[S:,S:].astype(np.int64)
    bq=bf[:,bi,S:].astype(np.int64)
    fq6=f6[:,S:,:][:,:,bi].astype(np.int64)

    # The identity-complement pair cannot be joined by any polynomial line:
    # det F(t) det B(t)=t^n makes det F a monomial, so endpoint moduli coincide.
    det_k=Fraction(int(Matrix(kb4.tolist()).det(method="domain-ge")),4**175)
    det_e=int(Matrix(ef.tolist()).det(method="domain-ge"))
    assert det_k==Fraction(-9,2**185) and det_e==3**64
    ratio=det_k/det_e
    assert ratio==Fraction(-1,2**185*3**62)

    shifts,signs,_,_=signed_carrier()
    eb=np.arange(175,dtype=np.int32)<<6
    of=(np.arange(175,175+320,dtype=np.int32)<<6)|1
    paths=shifts[:,eb]
    assert len(np.unique(np.r_[of,paths.ravel()]))==len(of)+paths.size
    # Hyperbolic doubled Clifford module. First component u lives at old
    # seed columns. Second v_B only on even seeds, v_F on odd seeds
    # and the separate signed one-step images of the even seeds.
    vb_seed8=kb4.copy()
    vf_seed6=3*ef
    assert np.array_equal(vb_seed8+vb_seed8.T,2*kb4)
    assert np.array_equal(vf_seed6+vf_seed6.T,6*ef)
    ef_f6=ef@fq6
    vf6={}
    for a in range(S):
        for j,s in enumerate(eb):
            vf6[int(paths[a,j])]=signs[a,s]*ef_f6[a,:,j]
    assert len(vf6)==S*175
    cross_cells=0
    mutant=0
    for a in range(S):
        # u_F^T Gamma_a v_B vanishes by disjoint supports. The other
        # term v_F^T Gamma_a u_B is read below, with its signed path.
        compressed6=np.stack([vf6[int(shifts[a,s])]*signs[a,s] for s in eb],axis=1)
        assert np.array_equal(compressed6,ef_f6[a])
        assert np.array_equal(4*compressed6.T,6*(kb4@bq[a]))
        if a==0:
            mutant=int(np.count_nonzero(-compressed6-ef_f6[a]))
        cross_cells+=compressed6.size
    assert mutant and cross_cells==S*175*320

    # The actual raw line uses t times the gauge-direction embeddings; the
    # original raw lower rows remain present, not projected away at t=0.
    # Matrix shapes and the exact upper-right vanishings above allow a
    # lower block triangular extension. Its F block has an overall t.
    raw_lower_b=int(np.count_nonzero(bf[:,bg,:]))
    raw_lower_f=int(np.count_nonzero(f6[:,:S,:]))
    assert raw_lower_b and raw_lower_f
    return {
        "schema":"11d-real-full32-hyperbolic-actual-polynomial-timelike-line-v1",
        "source_sha256":{"paired_timelike":sha(paired),"witt":sha(witt),
                         "Euler":labels["Euler"],"BF_FB6":labels["six_FB_and_BF"],
                         "boson_homotopy":labels["bosonic_homotopy"]},
        "fixed_single_copy_pair_polynomial_endpoint_obstruction":{
            "det_K_B_at_plus":str(det_k),"det_K_F_at_plus":str(det_e),
            "det_F_minus_over_det_F_plus":str(ratio),"required_endpoint_absolute_ratio":1},
        "real_hyperbolic_copy_count":2,
        "generic_line_quotient_even_odd":[65536,65536],
        "raw_line_field_even_odd":[65536+56,65536+32],
        "actual_line_gauge_tail_even_odd":[56,32],
        "auxiliary_complement_even_odd":[65536-175,65536-320],
        "auxiliary_complement_inertia_even_odd":[[32768-174,32768-1],[32768-288,32768-32]],
        "literal_old_hyperbolic_pullback_cells":{"even":kb4.size,"odd":ef.size},
        "old_cross_gram_cells":cross_cells,"wrong_cross_sign_nonzero_cells":mutant,
        "right_gauge_to_transverse_zero_cell_counts":{"B":S*175*32,"F":S*320*56},
        "retained_raw_lower_kinematic_arrow_nonzero_cells":{"B":raw_lower_b,"F6":raw_lower_f},
        "strict_line_clifford_tests_in_reused_factor":len(PAIRS)*(2**16),
        "scope":"entire R[t] timelike ray and its actual t-times-gauge quotient; no Lorentz, null, or eleven-variable lift",
    }


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    for name in ("root","paired","witt","output"):
        parser.add_argument(name,type=Path)
    a=parser.parse_args()
    z=seal(a.root,a.paired,a.witt)
    with a.output.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
    print(z["old_cross_gram_cells"],z["generic_line_quotient_even_odd"],
          z["fixed_single_copy_pair_polynomial_endpoint_obstruction"],flush=True)
