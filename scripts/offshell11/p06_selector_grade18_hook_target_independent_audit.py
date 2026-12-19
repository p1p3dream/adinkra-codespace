#!/usr/bin/env python3
"""Independent corrected common-parameter h0/h2 hook selected-cell audit."""
import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as highest
import p06_grade20_q3_h3_selector_span as exterior

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
JOIN=BASE/'actual-image-curvature-fourform-grade18-full-eight-stream-rank.json'
JETS=BASE/'actual-image-curvature-fourform-grade18-hook-common-parameter-jets.json'
TARGET=BASE/'actual-image-curvature-fourform-grade18-hook-common-selector-gate.json'
OUT=BASE/'actual-image-selector-grade18-hook-target-independent-audit.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def selected_cell(source,output,pbw):
    states,starts,sizes,offsets,matrix=pbw
    index={state:i for i,state in enumerate(states)}
    after=defaultdict(int)
    right={}
    for generator,coefficient in ((0,1),(16,-1)):
        step,state=fock.generator_action(generator,54817)
        if step:right[state]=right.get(state,0)+step*coefficient
    assert right=={54816:-2}
    for state,scale in right.items():
        for mask,value in source.items():
            step,target=fock.direct_term_action(mask,state)
            if step:after[target]+=scale*value*step
    after={state:value for state,value in after.items() if value}
    target_index=index[output];total=0;row_terms=0
    for state,value in after.items():
        i=index[state]
        for j in range(sizes[i]):
            k=starts[i]+j
            if k!=target_index:continue
            raw=matrix[offsets[i]+j]
            assert raw%256==0
            factor=raw//256+(660 if k==i else 0)
            if factor:total+=value*factor;row_terms+=1
    return total,len(after),row_terms

def main():
    join=json.loads(JOIN.read_text());jets=json.loads(JETS.read_text());target=json.loads(TARGET.read_text())
    assert join['passed'] and jets['passed'] and target['raw_target_arithmetic_passed']
    highest.highest_weight_canaries()
    kernel=join['branches']['plus']['integer_kernel_basis']
    assert kernel==join['branches']['minus']['integer_kernel_basis'] and len(kernel)==5
    assert kernel[3][6]==13 and kernel[4][7]==104
    assert all(kernel[i][6]==kernel[i][7]==0 for i in range(3))
    assert kernel[3][7]==kernel[4][6]==0
    gamma=np.frombuffer(fock.GAMMA.read_bytes(),dtype='<i2',count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    forward=np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])
    pbw=fock.load_pbw();entries=[]
    for label,height,degree,scale,expected in [('q4-20010',0,6,8,-2471040),
                                                 ('q3-20100',2,8,16,131788800)]:
        item=next(e for e in jets['entries'] if e['label']==label)
        block=next(b for b in item['blocks'] if b['height']==height)
        path=ROOT/block['split_payload'];raw=path.read_bytes()
        assert sha(path)==block['split_payload_sha256'] and raw[:8]==b'P06H18J1'
        count=struct.unpack_from('<I',raw,8)[0]
        split=dict(struct.unpack_from('<Iq',raw,12+12*i) for i in range(count))
        assert len(split)==count and all((m&65535).bit_count()==height for m in split)
        unit=exterior.exterior_transform(split,forward,scale)
        actual,after,row_terms=selected_cell(unit,26898,pbw)
        assert actual==expected
        entries.append({'label':label,'height':height,'formal_degree':degree,
                        'split_terms':len(split),'unit_terms':len(unit),
                        'after_T_support':after,'selected_PBW_row_terms':row_terms,
                        'right_Q_T_left_F_cell':[54817,26898,actual],
                        'source_coefficient_in_kernel':104 if label=='q4-20010' else 13,
                        'kernel_target_cell':actual*(104 if label=='q4-20010' else 13)})
    assert entries[0]['kernel_target_cell']==-256988160
    assert entries[1]['kernel_target_cell']==1713254400
    receipt={'schema':'p06-selector-grade18-hook-target-independent-audit-v1',
             'passed':True,'entries':entries,
             'highest_argument':'B=v2 wedge v3 wedge v4 and formal right charge r0 are highest under four Spin9 roots; nonzero Fhat targets lie on the top type768 line.',
             'height_argument':'On common A_prime=w1 wedge B, q4-20010 first height0 and q3-20100 first height2; six geometric columns first height at least4. With regular h=N+2ord_s, q4 has no h-1 correction; q3 h2 permits only h1=N1,j0 correction.',
             'scope':'Independent selected h0/h2 hook target and source-kernel normalization replay only. Ambient N1 correction exclusion and geometric h4 remain separate.',
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (JOIN,JETS,TARGET,fock.PBW,fock.GAMMA)}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),entries)

if __name__=='__main__':main()
