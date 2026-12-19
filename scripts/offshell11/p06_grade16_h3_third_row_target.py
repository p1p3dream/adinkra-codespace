#!/usr/bin/env python3
"""Exact third grade16 h3 hook row distinguishing q3 and q5."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

import p06_grade16_h3_hook_target_preflight as target_api
import p06_grade16_q4_h1_independent_audit as n0_api
import p06_grade24_h3_f1_probe as fock
import p06_selector_split_to_unit_fock_adapter as rotor_api
import vector_grade14_transverse_scalar_coordinate_charge_dual as join_api
from p06_selector_exterior_block_rotor import transform

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
TARGET=target_api.OUT
N0=n0_api.N0
OUT=P06/'actual-image-curvature-fourform-grade16-h3-third-row-target.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    target=json.loads(TARGET.read_text());n0=json.loads(N0.read_text())
    assert target['passed'] and n0['passed']
    gamma=np.frombuffer(fock.GAMMA.read_bytes(),dtype='<i2',count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    forward=np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])
    pbw=fock.load_pbw();inverse={state:i for i,state in enumerate(pbw[0])}
    row=[];details=[]
    for entry in target['entries']:
        path=ROOT/entry['split_payload'];assert sha(path)==entry['split_sha256']
        unit=transform(target_api.read(path),forward)
        records=sorted(unit.items())
        after,image,checks=target_api.action(fock.terms(records),records,pbw,inverse,46241)
        value=image.get(45673,0)
        row.append(value*entry['factor_to_common_integer_scale_1024'])
        details.append({'label':entry['label'],'copy':entry['copy'],'raw_row':value,
                        'common_scale_row':row[-1],'after_T_support':len(after),
                        'full_Fhat_output':[[k,v] for k,v in sorted(image.items())],
                        'direct_term_checks':checks})
    assert row==[1779148800,41604710400,65894400]
    q5_entry=target['entries'][2]
    q5_source=transform(target_api.read(ROOT/q5_entry['split_payload']),forward)
    assert q5_source[2453668992]==-780
    direct_step,direct_state=fock.direct_term_action(2453668992,46240)
    assert (direct_step,direct_state)==(4,45673)
    import p06_grade24_h3_right_q_type768_probe as right_q
    mutation_image,_=right_q.left_f_after_t({direct_state:-2*direct_step},pbw,inverse)
    assert mutation_image.get(45673)==-5280
    rotor=rotor_api.load_h();_,join=join_api.read_join()
    corrections=[]
    for item in n0['entries']:
        ket=n0_api.native_operator(item['typed_free_records'],46241,rotor,join)
        value=n0_api.f_row(ket,45673,rotor,pbw,inverse)
        assert value==[0,0]
        corrections.append({'sector':item['sector'],'split_ket_support':len(ket),
                            'Fhat_row':[str(x) for x in value]})
    receipt={'schema':'p06-grade16-h3-third-row-target-v1','passed':True,
             'unit_input_output':[46241,45673],'common_integer_source_scale':1024,
             'hook_row':row,'details':details,'complete_sN0_two_highest_rows':corrections,
             'q5_unit_coefficient_mutation':{'mask':2453668992,'old_coefficient':-780,
                                             'new_coefficient':-779,'raw_target_delta':-5280,
                                             'common_scale_target_delta':-84480},
             'scope':'Third common-A\' h3 target row and complete s*N0 two-line zero correction. N2 raw weight-basis correction is separately audited; no full selector inference here.',
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (TARGET,N0,fock.PBW,fock.GAMMA,join_api.JOIN)}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),row)

if __name__=='__main__':main()
