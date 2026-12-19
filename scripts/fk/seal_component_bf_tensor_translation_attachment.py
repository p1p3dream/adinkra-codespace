#!/usr/bin/env python3
"""Exact tests for a no-mode odd tensor attachment and its origin obstruction."""
from argparse import ArgumentParser
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from seal_component_euler_action_signature import B,D,PAIRS,S,header,sha
from seal_frozen_opposite_pair_membership import elimination


def rank(m):
    return len(elimination(m%257,257)[1])


def seal(root,action,top):
    old=json.loads(action.read_bytes())["inputs_sha256"]
    ref=json.loads(top.read_bytes())
    assert ref["whole_generic_quotient_even_odd"] == [1496,960]
    assert ref["remaining_odd_AA_actual_quotient_cell"]["defect_after_subtracting_translation"] == -3
    manifest=json.loads((root/"docs/11d-offshell-work/P00/legacy-layouts.json").read_bytes())
    spec=manifest["formats"]["H1760MJ1"]
    gp=root/spec["path"]
    bg=root/"results/component_boson_closure_gauge_homotopy_v1/device.json.bin"
    assert sha(gp)==spec["sha256"]==ref["source_sha256"]["gamma"]
    assert sha(bg)==old["bosonic_homotopy"]
    gi=np.frombuffer(gp.read_bytes(),dtype="i1",offset=8+2*1024*8,count=(D+1)*S*S)
    ga=gi.reshape(D+1,S,S).astype(np.int64)
    gamma,charge=ga[:D],ga[-1]
    charge_symbol=charge@gamma
    assert np.array_equal(charge_symbol,charge_symbol.transpose(0,2,1))
    bo,_=header(bg,b"BOSGAUH1","<4IQ")
    kappa=np.memmap(bg,dtype="<i4",mode="r",offset=bo+8*len(PAIRS)*66*B,shape=(D,len(PAIRS)))
    aa,bb=np.array(PAIRS).T
    # Contraction by charge on W=C+(V tensor C^vee) selects the upper-left
    # J block. This verifies the polarized Y_a X_b paths for all pairs.
    assert np.array_equal(charge_symbol[:,aa,bb],kappa)
    assert np.array_equal(charge_symbol[:,bb,aa],kappa)

    axes=np.eye(D,dtype=np.int64)
    pair_basis=list(combinations(range(D),2))
    wsize=(D+1)*S
    samples={}
    for name,p in [("timelike",axes[0]),("null",axes[0]+axes[1])]:
        dp=np.kron(p.reshape(1,D),np.eye(S,dtype=np.int64))
        g=np.stack([p[i]*axes[j]-p[j]*axes[i] for i,j in pair_basis],axis=1)
        assert not (p@g).any()
        kg=np.einsum("i,ijk->jk",p,charge_symbol)
        k=np.zeros((wsize,wsize),dtype=np.int64)
        k[:S,:S],k[:S,S:],k[S:,:S]=kg,dp,dp.T
        assert np.array_equal(k,k.T)
        assert not (dp@np.kron(g,np.eye(S,dtype=np.int64))).any()
        assert rank(g)==10 and rank(k)==64
        samples[name]={"uncovered_charge_block_rank":rank(kg),"J_kinetic_rank":rank(k),
                       "J_gauge_rank":rank(g)*S,"J_Euler_kernel_mod_gauge":0}
    assert samples["null"]["uncovered_charge_block_rank"]==16
    assert samples["timelike"]["uncovered_charge_block_rank"]==32

    # U_00 on companion nine-forms is -P_0^sharp; choose a vector-carrier
    # test, then X_0 inserts that A_9 result into new charge slot 0.
    q=0
    carrier=0
    phi=-gamma[0,:,q]  # lower timelike Clifford generator
    spin=int(np.flatnonzero(phi)[0])
    assert spin==17 and phi[spin]==-1
    entry=-2*int(phi[spin])
    assert entry==2
    a_raw=(D+len(pair_basis))*66
    a_quotient=20*66
    return {
        "schema":"11d-BF-odd-tensor-translation-attachment-obstruction-v1",
        "source_sha256":{"base_action_receipt":sha(action),"top_form_receipt":sha(top),
                         "gamma":spec["sha256"],"boson_homotopy":old["bosonic_homotopy"]},
        "underlying_W_raw":wsize,"underlying_W_quotient":64,
        "actual_all_pair_YX_translation_coefficients":int(kappa.size),
        "samples":samples,"tensor_attachment_raw_odd_fields":a_raw*wsize,
        "tensor_attachment_generic_odd_fields":a_quotient*64,
        "total_generic_even_odd":[1496,960+a_quotient*64],
        "odd_mix_failure_at_origin":{
            "charges":[q,q],"input_old_companion_dual_bivector":[0,1],
            "input_old_companion_dual_spinor":spin,"output_even_BF_dual_bivector":[0,1],
            "output_even_BF_carrier_grade":1,"output_even_BF_carrier_vector_axis":carrier,
            "output_new_charge_slot":q,"residual":entry},
        "scope":"exact even BF translation insertion, with blocked odd-only attachment and no full closure",
    }


if __name__ == "__main__":
    parser=ArgumentParser(description=__doc__)
    for name in ("root","action","top","output"):
        parser.add_argument(name,type=Path)
    a=parser.parse_args()
    z=seal(a.root,a.action,a.top)
    with a.output.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
    print(z["actual_all_pair_YX_translation_coefficients"],z["samples"],z["odd_mix_failure_at_origin"])
