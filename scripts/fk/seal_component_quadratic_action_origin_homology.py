#!/usr/bin/env python3
"""Check the constrained AA first jet and old-boson OO degree-two necessities."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

import numpy as np

from seal_component_euler_action_signature import header,sha,D,S,B,F,PAIRS
from seal_frozen_opposite_pair_membership import elimination


def seal(root, action, mixed):
    a=json.loads(action.read_bytes())
    m=json.loads(mixed.read_bytes())
    assert m["exact_kernel_dimension"]==1 and m["action_baseline_sha256"]==sha(action)
    inp = {name:root/rel for name,rel in (
        ("fermionic_homotopy","component_fermion_closure_euler_homotopy_v1/device.json.bin"),
        ("bosonic_homotopy","component_boson_closure_gauge_homotopy_v1/device.json.bin"),
        ("Euler","component_susy_euler_polynomial_v1/device.json.bin"),
        ("six_FB_and_BF","component_susy_gauge_polynomial_v1/device.json.bin"))}
    assert {k:sha(v) for k,v in inp.items()}==a["inputs_sha256"]
    E=inp["Euler"]; J=inp["fermionic_homotopy"]; Q=inp["six_FB_and_BF"]; HB=inp["bosonic_homotopy"]
    e0,_=header(E,b"EQSUSYP1","<6IQ4i")
    j0,_=header(J,b"FERMEUH1","<6I2Q")
    q0,_=header(Q,b"QGAUGEP1","<4IQ")
    b0,stats=header(HB,b"BOSGAUH1","<4IQ")
    assert stats[0]==0 and stats[-1]==D*len(PAIRS)*B*B
    moments=list(combinations_with_replacement(range(D),2))
    K=np.memmap(E,dtype="<i2",mode="r",offset=e0,shape=(len(moments),232,232))
    ES=np.memmap(E,dtype="<i2",mode="r",offset=e0+K.nbytes,shape=(D,F,F))
    J9=np.memmap(J,dtype="<i2",mode="r",offset=j0+2*D*F*F,shape=(len(PAIRS),F,F))
    BF=np.memmap(Q,dtype="<i4",mode="r",offset=q0,shape=(S,B,F))
    t=np.memmap(HB,dtype="<i4",mode="r",offset=b0+8*len(PAIRS)*66*B,shape=(D,len(PAIRS)))
    assert np.max(np.abs(t))==1
    boson_fields=moments+list(combinations(range(D),3))
    assert len(boson_fields)==B
    slots=[]
    kinetic_ranks=[]
    for r in range(D):
        G={i for i,axes in enumerate(boson_fields) if r in axes}
        C=sorted(set(range(B))-G)
        X=K[moments.index((r,r)),:B,:B].astype(np.int64)
        assert len(G)==56 and len(C)==175
        assert not X[sorted(G)].any() and not X[:,sorted(G)].any()
        assert len(elimination(X[np.ix_(C,C)]%257,257)[1])==175
        slots.append(G)
        kinetic_ranks.append({"momentum_axis":r,"gauge_rank":56,"complement_rank":175})
    forcing=[]
    for col in range(B):
        r=[j for j in range(D) if col not in slots[j]][:4]
        assert len(r)==4 and not set.intersection(*(slots[j] for j in r))
        forcing.append(r)

    diag=[]
    count=0; mixed_count=0; mutation={}
    e=np.asarray(ES,dtype=np.float64)
    jmax=int(np.max(np.abs(J9)))
    emax=int(np.max(np.abs(ES)))
    bmax=int(np.max(np.abs(BF)))
    bound=(F*F*jmax*jmax*emax+108*jmax)
    assert bound<2**53 and F*bmax*jmax<2**53
    for a0,b in PAIRS:
        if a0!=b:
            continue
        pair=PAIRS.index((a0,b))
        j=np.asarray(J9[pair],dtype=np.float64)
        bilinear=t[:,pair].astype(np.int64)
        assert bilinear.any()
        r=(j@e)@j+108*bilinear[:,None,None]*j
        assert not r.any(),(a0,np.argwhere(r)[0])
        count+=r.size
        z=np.asarray(BF[a0],dtype=np.float64)@j
        assert not z.any()
        mixed_count+=z.size
        if a0==0:
            bad=(j@e)@j-108*bilinear[:,None,None]*j
            mutation={"wrong_translation_sign":int(np.count_nonzero(bad))}
            assert mutation["wrong_translation_sign"]
        diag.append({"charge":a0,"pair":pair,"kappa_coefficients":bilinear.tolist()})
    assert len(diag)==32 and count==32*D*F*F and mixed_count==32*B*F

    ab=32768-a["generic_old_quotient"]["bosons"]
    af=32768-a["generic_old_quotient"]["fermions"]
    pos,neg,zero=a["all_coordinate_charge_diagonals"][0]["inertia"]
    assert all(x["inertia"]==[pos,neg,zero] for x in a["all_coordinate_charge_diagonals"])
    assert af%2==0 and ab-af==pos+neg==145
    return dict(schema="11d-quadratic-action-origin-homology-and-mixed-AA-necessities-v1",
        ring="R[p0,...,p10], unreduced",
        sources_sha256={"action":sha(action),"mixed":sha(mixed),**a["inputs_sha256"]},
        allowed_new_old_boson_source_degree=2,
        assumptions=dict(frozen_old_maps=True,block_diagonal_quadratic_kinetics=True,
            constant_non_degenerate_auxiliary_Hessians=True,no_auxiliary_gauge_or_constraints=True,
            constant_auxiliary_boson_return=True),
        old_boson_constant_mod_gauge_Hom_injectivity=dict(
            coordinate_kinetic_ranks=kinetic_ranks,personalized_forcing_axes=forcing,
            for_all_231_input_coordinates=True,degree_two_OO="R_a D^-1 R_b^T + R_b D^-1 R_a^T = 0"),
        coupled_origin_necessities=dict(odd_homology_dimension=0,even_homology_dimension=145,
            even_homology_real_signature=[pos,neg],
            old_fermion_homology_image="im J9_aa",odd_to_even_U_and_even_to_odd_V_equal_rank=True,
            first_size_admissible_counts={"aux_bosons":ab,"aux_fermions":af},
            forced_first_size_even_auxiliary_Hessian_signature=[af//2+pos,af//2+neg],
            any_size_even_signature_imbalance_neg_minus_pos=neg-pos,
            wrong_signature_excluded_even_if_generic_size_passes=True),
        polynomial_projector_corollary=dict(
            literal_identity="J9_aa E(p) J9_aa = -108 kappa_a(p) J9_aa",
            checks=count,bosonic_return_identity="BF_a J9_aa = 0",bosonic_return_checks=mixed_count,
            diagonal_translation=diag,mutation=mutation,arithmetic_dot_product_bound=bound),
        all_mixed_and_AA_blocks_solved=False,actual_full_size_module_constructed=False,
        independent_frozen_F_K_claim=False)


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for k in ("root","action","mixed","output"):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    z=seal(a.root,a.action,a.mixed)
    with a.output.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
    print(z["coupled_origin_necessities"],z["polynomial_projector_corollary"]["checks"],flush=True)
