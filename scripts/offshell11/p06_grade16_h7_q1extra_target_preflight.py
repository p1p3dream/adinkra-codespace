#!/usr/bin/env python3
"""Exact q1-extra h7 target and two-dimensional grade16 residual rows."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

import numpy as np

import p06_grade16_h3_hook_target_preflight as action_api
import p06_grade24_h3_f1_probe as fock
from p06_selector_exterior_block_rotor import transform

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
JETS=P06/'actual-image-curvature-fourform-grade16-q1-q3-common-parameter-jets.json'
GEOMETRIC=P06/'actual-image-curvature-fourform-grade16-h7-geometric-target-preflight.json'
FULL=P06/'actual-image-curvature-fourform-grade16-full13-stream-rank.json'
H5=P06/'actual-image-curvature-fourform-grade16-h5-complete-ambient-three-row-rank.json'
OUT=P06/'actual-image-curvature-fourform-grade16-h7-two-line-target-preflight.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    jets=json.loads(JETS.read_text());geometric=json.loads(GEOMETRIC.read_text())
    full=json.loads(FULL.read_text());h5=json.loads(H5.read_text())
    assert all(x['passed'] for x in (jets,geometric,full,h5))
    entry=next(x for x in jets['rows'] if x['label']=='q1-00100-copy1')
    block=entry['blocks'][0]
    assert block['height']==7 and block['radical_degree']==7
    path=ROOT/block['payload'];blob=path.read_bytes();assert sha(path)==block['payload_sha256']
    assert blob[:8]==b'P06H16J1'
    n=struct.unpack_from('<I',blob,8)[0];assert n==275808
    split=dict(struct.unpack_from('<Iq',blob,12+12*i) for i in range(n))
    assert len(split)==n
    gamma=np.frombuffer(fock.GAMMA.read_bytes(),dtype='<i2',count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    forward=np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])
    unit=transform(split,forward)
    assert len(unit)==275808
    records=sorted(unit.items());prepared=fock.terms(records)
    pbw=fock.load_pbw();inverse={state:i for i,state in enumerate(pbw[0])}
    inputs=(54817,5864,6169,27031,5737,49769,46241)
    extra={}
    for inp in inputs:
        after,image,checks=action_api.action(prepared,records,pbw,inverse,inp)
        extra[str(inp)]={'after_T_support':len(after),
                         'F_T_right_r':[[k,v] for k,v in sorted(image.items())],
                         'direct_term_checks':checks}
    assert unit[1268029152]==-3194880
    import p06_grade24_h3_right_q_type768_probe as right_q
    step,state=fock.direct_term_action(1268029152,54816)
    mutation_image,_=right_q.left_f_after_t({state:-2*step},pbw,inverse)
    assert mutation_image=={26898:42240,38433:-42240}
    # Split q1-extra is actual T(A'), so its forward rotor integer source
    # is 2^14*T(A'). The geometric source integer scale is 2^15*T(A').
    assert geometric['common_integer_source_scale']==32768
    residual={}
    for branch in ('plus','minus'):
        basis=full['branch_results'][branch]['integer_kernel_basis']
        expected=h5['branch_results'][branch]['kernel_basis_in_K0_to_K4']
        assert expected==([[0,-17,0,59,0],[0,240,0,0,59]] if branch=='plus'
                         else [[0,-17,0,59,0],[0,-240,0,0,59]])
        vectors=[[sum(coef*basis[i][col] for i,coef in enumerate(v)) for col in range(13)]
                 for v in expected]
        assert vectors[0][7]==0 and vectors[1][7]==14573
        rows=[]
        for inp,out in ((54817,26898),(27031,5739),(5737,5739),(46241,45673)):
            geometric_values=[dict(e['rows'][str(inp)]['F_T_right_r']).get(out,0)*e['factor_to_common_integer_scale_32768']
                              for e in geometric['entries']]
            extra_value=dict(extra[str(inp)]['F_T_right_r']).get(out,0)*2
            values=[]
            for v in vectors:
                values.append(sum(v[col]*x for col,x in zip((0,2,4,6),geometric_values))
                              +v[7]*extra_value)
            rows.append({'unit_input_output':[inp,out],'residual_V1_V2_target':values,
                         'q1extra_common_scale_target':extra_value})
        residual[branch]={'source_vectors_in_13_columns':vectors,'target_rows':rows}
    receipt={'schema':'p06-grade16-h7-two-line-target-preflight-v1','passed':True,
             'valid_selector_inference':False,
             'common_integer_source_scale':32768,
             'q1extra_split_payload_sha256':sha(path),'q1extra_split_terms':n,'q1extra_unit_terms':len(unit),
             'q1extra_one_coefficient_mutation':{'unit_mask':1268029152,'old_coefficient':-3194880,
                                                 'new_coefficient':-3194879,
                                                 'unit_row_delta':42240,
                                                 'common_scale_row_delta':84480},
             'q1extra_rows':extra,'residual_by_branch':residual,
             'scope':'Exact common-A\' raw h7 target rows for both h5 residual source lines, including the large q1-extra theta18 channel at consistent scale. Complete h6=N6+sN4+s²N2+s³N0 correction quotient is untested.',
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (JETS,GEOMETRIC,FULL,H5,fock.GAMMA,fock.PBW)}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),[(b,[r['residual_V1_V2_target'] for r in x['target_rows']]) for b,x in residual.items()])

if __name__=='__main__':main()
