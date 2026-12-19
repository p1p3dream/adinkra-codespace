#!/usr/bin/env python3
"""Exact top-form parity-breaking and shared auxiliary translation controls."""
from argparse import ArgumentParser
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from seal_component_euler_action_signature import B,D,F,PAIRS,S,header,sha
from seal_frozen_opposite_pair_membership import elimination


def seal(root,action,graded):
    base=json.loads(action.read_bytes())["inputs_sha256"]
    companion=json.loads(graded.read_bytes())
    assert companion["full_generic_quotient_even_odd"] == [1495,960]
    eg=root/"results/component_susy_euler_polynomial_v1/device.json.bin"
    qg=root/"results/component_susy_gauge_polynomial_v1/device.json.bin"
    bg=root/"results/component_boson_closure_gauge_homotopy_v1/device.json.bin"
    fg=root/"results/component_fermion_closure_euler_homotopy_v1/device.json.bin"
    gm=json.loads((root/"docs/11d-offshell-work/P00/legacy-layouts.json").read_bytes())["formats"]["H1760MJ1"]
    gp=root/gm["path"]
    assert sha(eg)==base["Euler"] and sha(qg)==base["six_FB_and_BF"]
    assert sha(bg)==base["bosonic_homotopy"] and sha(gp)==gm["sha256"]
    assert sha(fg)==base["fermionic_homotopy"]
    assert gm["sha256"] == companion["source_sha256"]["gamma"]
    eo,_=header(eg,b"EQSUSYP1","<6IQ4i")
    qo,_=header(qg,b"QGAUGEP1","<4IQ")
    bo,_=header(bg,b"BOSGAUH1","<4IQ")
    fo,_=header(fg,b"FERMEUH1","<6I2Q")
    E=np.memmap(eg,dtype="<i2",mode="r",offset=eo+2*66*(B+1)**2,shape=(D,F,F)).astype(np.int64)
    BF=np.memmap(qg,dtype="<i4",mode="r",offset=qo,shape=(S,B,F)).astype(np.int64)
    t=np.memmap(bg,dtype="<i4",mode="r",offset=bo+8*len(PAIRS)*66*B,shape=(D,len(PAIRS)))
    j9=np.memmap(fg,dtype="<i2",mode="r",offset=fo+2*D*F*F,shape=(len(PAIRS),F,F))
    gs=np.frombuffer(gp.read_bytes(),dtype="i1",offset=8+2*1024*8,count=(D+1)*S*S)
    gs=gs.reshape(D+1,S,S).astype(np.int64)
    gamma,charge=gs[:D],gs[-1]
    bilinear=charge@gamma
    assert np.array_equal(bilinear,bilinear.transpose(0,2,1))
    eta=np.array([-1]+[1]*(D-1),dtype=np.int64)
    y1=(eta[:,None,None]*gamma).reshape(F,S)
    w=-E.reshape(D,D,S,F)
    pairs=list(combinations(range(D),2))
    zhat=np.stack([w[i,j] for i,j in pairs])
    assert np.array_equal(zhat@y1,9*np.stack([charge@gamma[i]@gamma[j] for i,j in pairs]))
    e_y=y1.T@E@y1
    assert np.array_equal(e_y,-90*bilinear)

    # Y_9 = -Zhat Y_1/2. Retain its integer numerator here.
    twice_y9=-(zhat@y1)
    cross=np.zeros((D,D,S,S),dtype=np.int64)
    for k,(i,j) in enumerate(pairs):
        cross[i,j]=twice_y9[k]
        cross[j,i]=-twice_y9[k]
    dy9=cross.reshape(D,F,S)
    assert np.array_equal(dy9,E@y1)
    gy=y1.T@dy9
    # Y^T H_F Y is (gy + gy^T)/2, equals -90 times actual kappa.
    num=gy+gy.transpose(0,2,1)
    assert np.array_equal(num,-180*bilinear)
    i,j=np.array(PAIRS).T
    assert np.array_equal(num[:,i,j],-180*t)
    wrong=int(np.count_nonzero(-num[:,i,j]+180*t))
    assert wrong
    assert not (dy9-E@y1).any()  # Y^T H J = 0; factor 1/2 cancels.
    bgamma=BF@y1
    assert not (bgamma+bgamma.transpose(2,1,0)).any()

    # Field and gauge symbols in the volume-dual top-form coordinates.
    contract=np.zeros((D,D,len(pairs)),dtype=np.int64)
    for k,(i,j) in enumerate(pairs):
        contract[i,j,k]=1
        contract[j,i,k]=-1
    assert np.array_equal(contract+contract.transpose(1,0,2),np.zeros_like(contract))
    points={}
    for name,p in [("timelike",np.eye(D,dtype=np.int64)[0]),
                   ("null",np.eye(D,dtype=np.int64)[0]+np.eye(D,dtype=np.int64)[1])]:
        gauge=np.einsum("i,ijk->jk",p,contract)
        kinetic=-90*np.outer(p,p)
        assert not (kinetic@gauge).any()
        gr=len(elimination(gauge%257,257)[1])
        kr=len(elimination(kinetic%257,257)[1])
        assert (gr,kr)==(10,1)
        points[name]={"gauge_rank":gr,"kinetic_rank":kr,"Euler_kernel_mod_gauge":0}
    assert t[0,0]==1
    # Odd BF one-form diagonal: prior product is J9 E/108; top
    # increment is -Y1 Y1^T E/90. Slot 33 is outside the actual e0 gauge.
    slot=S+1
    prior=int(j9[0,slot].astype(np.int64)@E[0,:,slot])
    correction=int(y1[slot,0]*(y1[:,0]@E[0,:,slot]))
    defect_num=5*prior-6*correction-1080*int(t[0,0])
    assert (prior,correction,defect_num)==(-108,0,-1620)
    return {
        "schema":"11d-even-top-form-graded-BF-translation-summand-v1",
        "source_sha256":{"Euler":base["Euler"],"BF_FB6":base["six_FB_and_BF"],
                         "boson_homotopy":base["bosonic_homotopy"],
                         "fermion_homotopy":base["fermionic_homotopy"],"gamma":gm["sha256"],
                         "graded_origin_receipt":sha(graded)},
        "top_form_raw_even_fields":D,
        "top_form_generic_even_quotient_fields":1,
        "whole_generic_quotient_even_odd":[1496,960],
        "top_kinetic_multiplier":-90,
        "gauge_rank_controls":points,
        "exact_Zhat_Y1_cells":int(twice_y9.size),
        "exact_HF_orthogonality_coefficient_cells":int(dy9.size),
        "old_B_gamma_symmetry_cells":int(B*len(PAIRS)),
        "actual_all_pair_translation_coefficients":int(t.size),
        "wrong_Y9_sign_nonzero_translation_cells":wrong,
        "timelike_diagonal_odd_AA_increment_rank":1,
        "remaining_odd_AA_actual_quotient_cell":{
            "charges":[0,0],"momentum_axis":0,"companion_one_form_input_and_output":slot,
            "prior_product_numerator_over_108":prior,
            "top_increment_numerator_over_minus_90":correction,
            "defect_after_subtracting_translation":defect_num//540},
        "scope":"top-form translation and all polarized even mixed terms adjoining the refined graded witness; no full closure",
    }


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    for name in ("root","action","graded","output"):
        parser.add_argument(name,type=Path)
    a=parser.parse_args()
    z=seal(a.root,a.action,a.graded)
    with a.output.open("x") as out:
        json.dump(z,out,indent=2,sort_keys=True)
        out.write("\n")
    print(z["actual_all_pair_translation_coefficients"],z["old_B_gamma_symmetry_cells"],
          z["gauge_rank_controls"],flush=True)
