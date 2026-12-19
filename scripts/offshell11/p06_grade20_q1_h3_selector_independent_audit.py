#!/usr/bin/env python3
"""Independent source assembly and direct-word replay of the q1 h3 rank-two gate."""

import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as old

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
TARGET=BASE/'actual-image-curvature-fourform-grade20-q1-h3-selector-span.json'
OLD_SOURCE=BASE/'actual-image-curvature-fourform-grade24-unit-spin-rotor-bridge.bin'
NOLD=BASE/'actual-image-curvature-fourform-grade24-h3-type768-nold-independent-audit.json'
CHARACTER=BASE/'actual-image-curvature-fourform-grade24-radical-constraint-character.json'
OUT=BASE/'actual-image-curvature-fourform-grade20-q1-h3-selector-independent-audit.json'

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def wedge(left,right):
    if left&right:return None,0
    crossing=sum((right&((1<<a)-1)).bit_count() for a in range(32) if left>>a&1)
    return left|right,(-1 if crossing%2 else 1)

def lefschetz(state,divisor):
    out=defaultdict(int)
    for i in range(16):
        pair=(1<<i)|(1<<(31-i))
        sgn=-1 if (i&21).bit_count()%2 else 1
        for mask,c in state.items():
            target,sign=wedge(pair,mask)
            if target is not None:out[target]+=sgn*sign*c
    assert all(v%divisor==0 for v in out.values())
    return {k:v//divisor for k,v in out.items() if v}

def rotor_expand(formal,rotor):
    out=defaultdict(int)
    for mask,c in formal.items():
        factor=16//(1<<(mask.bit_count()//2))
        state={0:c*factor}
        for old_label in range(32):
            if not(mask>>old_label&1):continue
            nxt=defaultdict(int)
            for word,v in state.items():
                for new_label in range(32):
                    z=int(rotor[new_label,old_label])
                    if not z or word>>new_label&1:continue
                    target,sgn=wedge(word,1<<new_label)
                    nxt[target]+=v*z*sgn
            state={k:v for k,v in nxt.items() if v}
        for k,v in state.items():out[k]+=v
    return {k:v for k,v in out.items() if v}

def act(records,state):
    out=defaultdict(int)
    for mask,c in records:
        z,target=old.direct_term_action(mask,state)
        if z:out[target]+=c*z
    return {k:v for k,v in out.items() if v}

def run(records,input_state,pbw):
    radical={}
    for label,coefficient in ((0,1),(16,-1)):
        z,target=old.generator_action(label,input_state)
        if z:radical[target]=radical.get(target,0)+coefficient*z
    assert radical
    after=defaultdict(int)
    for state,c in radical.items():
        for target,z in act(records,state).items():after[target]+=c*z
    after={k:v for k,v in after.items() if v}
    states,starts,sizes,offsets,matrix=pbw
    inverse={s:i for i,s in enumerate(states)}
    output=defaultdict(int)
    for state,c in after.items():
        if abs(old.charge(state))!=6:continue
        row=inverse[state]
        for j in range(sizes[row]):
            col=starts[row]+j
            numerator=matrix[offsets[row]+j]
            assert numerator%256==0
            factor=numerator//256+(660 if col==row else 0)
            if factor:output[states[col]]+=c*factor
    return after,{k:v for k,v in output.items() if v}

def main():
    saved=json.loads(TARGET.read_text());assert saved['passed'] is False
    assert json.loads(NOLD.read_text())['determinant_gaussian_integer'][0]!=0
    ch=json.loads(CHARACTER.read_text())
    assert ch['h3_candidate_dimensions_by_target']['768']==2
    gamma_blob=old.GAMMA.read_bytes()
    gamma=np.frombuffer(gamma_blob,dtype='<i2',count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    rotor=np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])
    z4={(1<<30)|(1<<31):-16}
    l1=lefschetz(z4,1)
    l3=lefschetz(lefschetz(lefschetz(z4,1),2),3)
    assert len(l1)==14 and len(l3)==364
    assert {(m&65535).bit_count() for m in l1}=={1}
    assert {(m&65535).bit_count() for m in l3}=={3}
    formal=[{m:a*l3.get(m,0)+b*l1.get(m,0) for m in set(l1)|set(l3)}
            for a,b in ((-3,24),(43,52))]
    units=[rotor_expand(s,rotor) for s in formal]
    assert len(units[0])==len(units[1])==1512
    archive=dict(old.load_source())
    assert units[0]==archive
    pbw=old.load_pbw()
    outputs=[]
    for unit in units:
        records=sorted(unit.items())
        first=run(records,54817,pbw)
        second=run(records,5864,pbw)
        outputs.append((first,second))
    for j in range(2):
        assert sorted(outputs[j][0][0].items())==[tuple(x) for x in saved[f'after_T_K{j}']]
        assert sorted(outputs[j][0][1].items())==[tuple(x) for x in saved[f'F_T_r_K{j}']]
        assert sorted(outputs[j][1][0].items())==[tuple(x) for x in saved[f'second_after_T_K{j}']]
        assert sorted(outputs[j][1][1].items())==[tuple(x) for x in saved[f'second_F_T_r_K{j}']]
    matrix=[[outputs[0][0][1][26898],outputs[1][0][1][26898]],
            [outputs[0][1][1][27070],outputs[1][1][1][27070]]]
    det=matrix[0][0]*matrix[1][1]-matrix[0][1]*matrix[1][0]
    assert matrix==saved['two_input_target_matrix'] and det==saved['two_input_target_determinant']==-29844679163904000
    mutant={m:44*l3.get(m,0)+52*l1.get(m,0) for m in set(l1)|set(l3)}
    changed=run(sorted(rotor_expand(mutant,rotor).items()),54817,pbw)[1][26898]-outputs[1][0][1][26898]
    assert changed==saved['source_mutation']['first_target_delta']==33792000
    result={'schema':'p06-grade20-q1-h3-selector-independent-audit-v1','passed':False,
            'valid_selector_inference':False,
            'superseded_by':'actual-image-curvature-fourform-grade20-common-parameter-selector.json',
            'rejection_reason':'The raw h3 source was evaluated on A=p wedge B while interpreting old columns as P_G-composed parameter maps. On this parameter P_G A=s A, so the archived T(A) h3 terms omit an s factor. The common parameter A_prime=w1 wedge B must be used instead.',
            'formal_supports':[len(x) for x in formal],
            'unit_supports':[len(x) for x in units],
            'right_Q_then_T_then_left_F_checked_on_inputs':[54817,5864],
            'two_input_target_matrix':matrix,'determinant':det,
            'mutation_delta':changed,
            'q1_theta22_h3_delay':'On A=p wedge B, i_p A=s B; L^4 Z3(B) has radical N5, hence s times it begins at h7 and cannot enter h3.',
            'complete_h3_type768_correction_dimensions':{'N0':0,'N2':2},
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (TARGET,OLD_SOURCE,NOLD,CHARACTER,old.GAMMA,old.PBW)},
            'scope':'Historical exact PBW arithmetic only. The two-input rank is not a valid selector no-go for the five-channel parameter family; see corrected common-parameter receipt.'}
    OUT.write_text(json.dumps(result,sort_keys=True,indent=2)+'\n')
    print(OUT,sha(OUT))

if __name__=='__main__':main()
