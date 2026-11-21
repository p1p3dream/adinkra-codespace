#!/usr/bin/env python3
"""Independent dual target and ambient-correction binder for grade-ten h2."""
from __future__ import annotations

from collections import defaultdict
from pathlib import Path
import hashlib
import itertools
import json
import struct

import numpy as np

import p06_grade10_q5_h2_independent_audit as source_audit
import p06_grade10_h0_independent_audit as fock_audit
import p06_grade24_h3_f1_probe as pbw_api

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
OUT=P06/'actual-image-curvature-fourform-grade10-q5-h2-three-hook-independent-audit.json'
ROWS=((54817,26898),(6169,5739),(32389,28566))

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def allowed_masks(source,target,degree):
    diff=source^target
    n=diff.bit_count()
    if n>degree or (degree-n)&1:return
    base=0;equal=[]
    for i in range(16):
        if diff>>i&1:
            base|=1<<(i if source>>i&1 else 31-i)
        else:equal.append(i)
    for pair in itertools.combinations(equal,(degree-n)//2):
        mask=base
        for i in pair:mask|=(1<<i)|(1<<(31-i))
        yield mask

def main():
    producer_path=P06/'actual-image-curvature-fourform-grade10-q5-h2-three-hook-necessary-gate.json'
    source_path=P06/'actual-image-curvature-fourform-grade10-q5-h2-independent-audit.json'
    jets_path=P06/'actual-image-curvature-fourform-grade10-q5-h2-filtered-jets.json'
    target_path=P06/'actual-image-curvature-fourform-grade10-q5-h2-dual-target-preflight.json'
    height_path=P06/'actual-image-curvature-fourform-grade10-h2-filtered-height-inventory.json'
    n1a_path=P06/'actual-image-selector-grade18-h4-n1-weight-row-shortcut.json'
    n1b_path=P06/'actual-image-selector-grade14-h2-n1-weight-row-independent-audit.json'
    h0_path=P06/'actual-image-curvature-fourform-grade10-q6-theta22-40010-h0-independent-audit.json'
    prod,source,jets,target,height,n1a,n1b,h0=[json.loads(p.read_text()) for p in
        (producer_path,source_path,jets_path,target_path,height_path,n1a_path,n1b_path,h0_path)]
    assert all(x['passed'] for x in (prod,source,jets,target,height,n1a,n1b,h0))
    assert height['remaining_possible_h2_multiplicity']==3
    assert len(height['s_dressed_channels_with_actual_first_height_h4'])==4
    assert h0['selected_value']==473932800
    gamma_path=ROOT/'results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin'
    gamma=np.frombuffer(gamma_path.read_bytes(),dtype='<i2',count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    transpose=(np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])).T
    options=[tuple((i,int(transpose[i,j])) for i in range(32) if transpose[i,j]) for j in range(32)]
    assert all(len(x)==2 for x in options)
    states,starts,sizes,offsets,matrix=pbw_api.load_pbw()
    reverse={out:[] for _,out in ROWS}
    for idx,state in enumerate(states):
        for j in range(sizes[idx]):
            oi=starts[idx]+j
            out=states[oi]
            if out not in reverse:continue
            raw=matrix[offsets[idx]+j]
            assert raw%256==0
            factor=raw//256+(660 if oi==idx else 0)
            if factor:reverse[out].append((state,factor))
    split=[];names=[];paths=[producer_path,source_path,jets_path,target_path,height_path,n1a_path,n1b_path,h0_path,gamma_path,pbw_api.PBW]
    for entry in jets['entries']:
        names.append(entry['name'])
        path=ROOT/entry['split_payload']
        split.append(source_audit.read(path,b'P06H10J1'))
        paths.append(path)
    assert names==target['source_names']
    computed=[];details=[]
    for inp,out in ROWS:
        right=defaultdict(int)
        for gen,sign in ((0,1),(16,-1)):
            coef,state=fock_audit.generator_action(gen,inp)
            if coef:right[state]+=sign*coef
        functional=defaultdict(int)
        for state,right_factor in right.items():
            for middle,fhat_factor in reverse[out]:
                for mask in allowed_masks(state,middle,12):
                    value=fock_audit.action(state,[fock_audit.term_prepare(mask,1)]).get(middle,0)
                    if value:functional[mask]+=right_factor*fhat_factor*value
        functional={m:v for m,v in functional.items() if v}
        dual=source_audit.pair_filtered(functional,options)
        values=[]
        for block in split:
            numerator=sum(block.get(mask,0)*coef for mask,coef in dual.items())
            assert numerator%64==0
            values.append(numerator//64)
        row=next(r for r in target['rows'] if (r['input'],r['output'])==(inp,out))
        assert values==[row['source_values'][name] for name in names]
        computed.append(values)
        details.append({'input':inp,'output':out,'right_q':dict(right),
                        'reverse_fhat':reverse[out],
                        'unit_functional_support':len(functional),
                        'dual_split_support':len(dual),
                        'values':values})
        print(inp,out,values,flush=True)
    (a,b,c),(d,e,f),(g,h,i)=computed
    det=a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)
    assert det==prod['raw_target_determinant']==7377973508505600000000
    first=[x for x in n1a['entries'] if x.get('unit_input')==54817 and x.get('unit_output')==26898 and 'sector' in x]
    assert [x['target_weight_columns_scanned_until_first_hit'] for x in first]==[24,63,63,135,351]
    assert all(x['first_nonzero_raw_weight_basis'] is None for x in first)
    for pair in ROWS[1:]:
        row=next(x for x in n1b['rows'] if (x['input'],x['output'])==pair)
        assert row['raw_weight_counts']==[24,63,63,135,351]
        assert any(row['positive_control'])
    receipt={'schema':'p06-grade10-q5-h2-three-hook-independent-audit-v1',
             'passed':True,'three_rows':details,'determinant':det,
             'source_all_mask_audit_sha256':sha(source_path),
             'N1_complete_raw_columns_per_row':636,
             's_dressed_q6_channels_first_height_h4':4,
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in paths},
             'scope':'Independent dual rotor/right-Q/full Fhat selected target rows for three primitive grade10 q5 h2 channels, with complete previously independently audited ambient N1 raw-basis zero rows and h0 elimination. Forces three channel coefficients zero only. Full38 C_sigma kernel, higher heights, mixed grades and off-shell remain open.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),det)

if __name__=='__main__':main()
