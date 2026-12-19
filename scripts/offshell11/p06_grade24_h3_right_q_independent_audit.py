#!/usr/bin/env python3
"""Independent direct-word and highest-type audit of the h3 right-Q witness."""

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as old
import p06_grade24_h3_type768_highest_gate as hw

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
TARGET=P06/"actual-image-curvature-fourform-grade24-h3-type768-right-q-obstruction.json"
SOURCE=P06/"actual-image-curvature-fourform-grade24-unit-spin-rotor-bridge.bin"
NOLD=P06/"actual-image-curvature-fourform-grade24-h3-type768-nold-independent-audit.json"
CHARACTER=P06/"actual-image-curvature-fourform-grade24-radical-constraint-character.json"
CYCLIC=ROOT/"docs/constrained-construction-regular-cyclic-source-bridge-proof-20260913.md"
OUT=P06/"actual-image-curvature-fourform-grade24-h3-right-q-independent-audit.json"


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def direct_source(mask_records,state):
    out=defaultdict(int)
    checked=0
    for mask,coefficient in mask_records:
        step,target=old.direct_term_action(mask,state)
        if step:out[target]+=coefficient*step
        checked+=1
    return {s:z for s,z in out.items() if z},checked


def load_unit_h3():
    data=SOURCE.read_bytes()
    assert data[:8]==b"P06A4U01" and struct.unpack_from("<I",data,8)[0]==16
    h,count=struct.unpack_from("<II",data,12)
    assert (h,count)==(3,1512)
    return [struct.unpack_from("<Iq",data,20+12*j) for j in range(count)]


def main():
    saved=json.loads(TARGET.read_text())
    assert saved["passed"] is False and saved["valid_selector_inference"] is False
    assert sha(SOURCE)==saved["input_sha256"][str(SOURCE.relative_to(ROOT))]
    assert sha(CYCLIC)==saved["input_sha256"][str(CYCLIC.relative_to(ROOT))]
    assert sha(NOLD) and json.loads(NOLD.read_text())["determinant_gaussian_integer"]==[150880859640836315938977694781276160000000,0]
    char=json.loads(CHARACTER.read_text())
    assert char["h3_candidate_dimensions_by_target"]["768"]==2
    assert char["n2_source_multiplicity_by_radical_form"]["768"]=={"36":1,"84":1}
    # Formal D charge labels use S, not raw source derivative -S^T.
    g=np.asarray(hw.read_gamma(),dtype=np.int64)
    H=np.eye(32,dtype=np.int64)+g[0]@(g[1]+g[6])
    highest_charge=H[:,0]
    assert [(j,int(z)) for j,z in enumerate(highest_charge) if z]==[(0,1),(16,-1)]
    roots=[g[2+i]@g[8+i] for i in range(3)]+[g[5]@g[0]]
    assert all(np.count_nonzero(E@highest_charge)==0 for E in roots)
    # B=v2 wedge v3 wedge v4 uses the first three positive B4 weights.
    B=(0,1,2)
    for root in range(4):
        transformed=[]
        for pos,v in enumerate(B):
            moved=hw.vector_raise(v,root)
            if moved:
                new=list(B);new[pos]=moved[0]
                if len(set(new))==3:transformed.append((tuple(sorted(new)),moved[1]))
        assert not transformed
    assert hw.TARGET==(3,3,3,1)
    h3=load_unit_h3()
    state=54817
    radical={}
    for label,sgn in ((0,1),(16,-1)):
        step,to=old.generator_action(label,state)
        if step:radical[to]=radical.get(to,0)+sgn*step
    assert radical=={54816:-2}
    after_t=defaultdict(int)
    direct_checks=0
    for input_state,coefficient in radical.items():
        got,checks=direct_source(h3,input_state)
        direct_checks+=checks
        for output,value in got.items():after_t[output]+=coefficient*value
    after_t={s:z for s,z in after_t.items() if z}
    assert sorted(after_t.items())==[tuple(x) for x in saved["after_T_scaled16"]]
    assert direct_checks==1512
    states,starts,sizes,offsets,matrix=old.load_pbw()
    index={s:i for i,s in enumerate(states)}
    out=defaultdict(int)
    used=[]
    for input_state,coefficient in after_t.items():
        if abs(old.charge(input_state))!=6:continue
        row=index[input_state]
        for j in range(sizes[row]):
            col=starts[row]+j
            numerator=matrix[offsets[row]+j]
            assert numerator%256==0
            factor=numerator//256+(660 if col==row else 0)
            if factor:
                used.append((input_state,states[col],factor))
                out[states[col]]+=coefficient*factor
    out={s:z for s,z in out.items() if z}
    assert sorted(out.items())==[tuple(x) for x in saved["F_T_r_scaled16_sqrt2"]]
    assert used==[(38433,26898,-660),(38433,38433,660)]
    # Mutation of the selected source coefficient must alter the witness.
    mutated=list(h3)
    mutation_index=599
    first_mask,first_value=mutated[mutation_index]
    assert (first_mask,first_value)==(2147598336,3072)
    mutated[mutation_index]=(first_mask,first_value+1)
    mut_t,_=direct_source(mutated,54816)
    original_t,_=direct_source(h3,54816)
    assert mut_t.get(38433,0)-original_t.get(38433,0)==2
    assert (mut_t.get(38433,0)-original_t.get(38433,0))*(-2)*(-660)==2640
    result={
        "schema":"p06-grade24-h3-right-q-independent-audit-v1",
        "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in [TARGET,SOURCE,NOLD,CHARACTER,CYCLIC,hw.GAMMA,old.PBW]},
        "formal_highest_charge_unit_numerator":[[0,1],[16,-1]],
        "four_raising_checks":4,
        "top_weight_doubled":[3,3,3,1],
        "direct_source_term_checks":direct_checks,
        "right_charge_input":[[54816,-2]],
        "after_T_scaled16":sorted(after_t.items()),
        "left_F_selected_matrix_entries":used,
        "F_T_r_scaled16_sqrt2":sorted(out.items()),
        "source_mutation_target_cell_change":2640,
        "complete_h3_type768_correction_dimensions":{"N0":0,"N2":2},
        "N2_N_old_injective_both_branches":True,
        "valid_selector_inference":False,
        "status":"UNDER_REVIEW",
        "scope":"One nonzero highest type768 right-Q h3 target and exclusion of the tested reduced-left type768 N2 corrections only. Coupling other reduced-left types to the right-active Morita spectator may supply additional total768 corrections. Full selector exclusion is withdrawn; no universal no-go or off-shell closure claim."
    }
    OUT.write_text(json.dumps(result,sort_keys=True,indent=2)+"\n")
    print(OUT,sha(OUT))


if __name__=="__main__":main()
