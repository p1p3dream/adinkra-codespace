#!/usr/bin/env python3
"""Independent selected Fock cell and highest-weight audit for grade20 K2."""
from __future__ import annotations

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade20_q3_h3_selector_span as q3
import p06_grade24_h3_right_q_type768_probe as highest
import p06_grade20_common_parameter_selector as common
from p06_psi_gamma_traceless_highest import source_step

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
OUT=BASE/'actual-image-selector-grade20-k2-target-independent-audit.json'

def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    target=json.loads(common.OUT.read_text())
    assert target['raw_target_arithmetic_passed'] and not target['valid_selector_inference']
    highest.highest_weight_canaries()
    data=common.Q3_SOURCE.read_bytes()
    assert data[:8]==b'P06G3LD1'
    count=struct.unpack_from('<I',data,8)[0]
    theta=dict(struct.unpack_from('<Iq',data,12+12*i) for i in range(count))
    for root in (2,1,0): theta=source_step(theta,root,False)
    formal=q3.formal_from_theta(theta)
    gamma=np.frombuffer(fock.GAMMA.read_bytes(),dtype='<i2',count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    g=gamma[0]@(gamma[1]+gamma[6])
    forward=np.eye(32,dtype=np.int64)+g
    inverse=np.eye(32,dtype=np.int64)-g
    assert np.array_equal(forward@inverse,2*np.eye(32,dtype=np.int64))
    split=q3.exterior_transform(formal,inverse,8)
    n1={mask:value//2 for mask,value in split.items() if (mask&65535).bit_count()==1}
    assert len(n1)==320 and all(value%2==0 for mask,value in split.items() if mask in n1)
    unit=q3.exterior_transform(n1,forward,8)
    assert len(unit)==3676
    # Independent direct exterior-word action, not the producer's pre-normalized term action.
    qinput={}
    for generator,coefficient in ((0,1),(16,-1)):
        factor,state=fock.generator_action(generator,54817)
        if factor:qinput[state]=qinput.get(state,0)+factor*coefficient
    assert qinput=={54816:-2}
    after=defaultdict(int)
    checks=0
    for state,right_factor in qinput.items():
        for mask,source_factor in unit.items():
            factor,out=fock.direct_term_action(mask,state)
            checks+=1
            if factor:after[out]+=right_factor*source_factor*factor
    after={state:value for state,value in after.items() if value}
    pbw=fock.load_pbw();states,starts,sizes,offsets,matrix=pbw
    index={state:i for i,state in enumerate(states)}
    output=31638
    total=0;terms=0
    for state,source_factor in after.items():
        i=index[state]
        for j in range(sizes[i]):
            k=starts[i]+j
            if states[k]!=output:continue
            raw=matrix[offsets[i]+j]
            assert raw%256==0
            coefficient=raw//256+(660 if k==i else 0)
            total+=source_factor*coefficient;terms+=1
    assert total==686400 and 440*total==302016000
    assert target['h1_K2_type768_canary']==[54817,31638,302016000]
    receipt={'schema':'p06-selector-grade20-k2-target-independent-audit-v1',
             'passed':True,'common_parameter':"A'=w1 wedge v2 wedge v3 wedge v4",
             'q3_relation_normalization':'S_q3(A_prime)=S_q3(p wedge B)/(2s)',
             'q3_formal_n1_source_terms':len(n1),'unit_source_terms':len(unit),
             'direct_exterior_term_checks':checks,'after_T_support':len(after),
             'selected_PBW_row_terms':terms,'q3_target_cell':total,
             'K2_coefficient':440,'K2_target_cell':440*total,
             'highest_checks':'B=v2 wedge v3 wedge v4 and formal r0 highest under four Spin9 roots; Fhat equivariant, so nonzero target lies in type768 highest line',
             'scope':'Independent selected target-cell replay and type768 highest check for corrected common grade20 parameter. Does not use demoted N2 correction-space claim or prove other K0/K1 selector directions.',
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (common.OUT,common.Q3_SOURCE,fock.PBW,fock.GAMMA)}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),len(after),terms,total,440*total)

if __name__=='__main__':main()
