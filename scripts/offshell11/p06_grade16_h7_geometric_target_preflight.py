#!/usr/bin/env python3
"""Common-parameter grade16 h7 geometric target rows at one integer scale."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

import p06_grade16_h3_hook_target_preflight as action_api
import p06_grade24_h3_f1_probe as fock
from p06_curvature_fourform_grade24_selector_weight_preflight import form_source,sign,wedge_l
from p06_selector_exterior_block_rotor import transform

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
JETS=P06/'actual-image-curvature-fourform-grade16-geometric-common-parameter-jets.json'
FULL=P06/'actual-image-curvature-fourform-grade16-full13-stream-rank.json'
OUT=P06/'actual-image-curvature-fourform-grade16-h7-geometric-target-preflight.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def lift(src,power):
    for divisor in range(1,power+1):src=wedge_l(src,divisor)
    return src

def main():
    jets=json.loads(JETS.read_text());full=json.loads(FULL.read_text())
    assert jets['passed'] and full['passed']
    gamma=np.frombuffer(fock.GAMMA.read_bytes(),dtype='<i2',count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    c=np.zeros((32,32),dtype=np.int64)
    for i in range(32):c[i,31-i]=sign(i)
    b3=form_source(gamma,c,(7,8,9),8)
    assert len(b3)==2
    forward=np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])
    pbw=fock.load_pbw();inverse={state:i for i,state in enumerate(pbw[0])}
    states=(54817,5864,6169,27031,5737,49769,46241)
    entries=[]
    for q,power,degree in ((1,6,14),(3,4,10),(5,2,6),(7,0,2)):
        split=lift(b3,power)
        unit=transform(split,forward)
        prepared=fock.terms(sorted(unit.items()))
        values={}
        for inp in states:
            after,image,checks=action_api.action(prepared,sorted(unit.items()),pbw,inverse,inp)
            values[str(inp)]={'after_T_support':len(after),'F_T_right_r':[[k,v] for k,v in sorted(image.items())],
                              'direct_term_checks':checks}
        entries.append({'q':q,'formal_degree':degree,'split_terms':len(split),'unit_terms':len(unit),
                        'raw_integer_source_scale':2**(degree+1),
                        'factor_to_common_integer_scale_32768':32768//(2**(degree+1)),
                        'rows':values})
    result={'schema':'p06-grade16-h7-geometric-target-preflight-v1','passed':True,
            'valid_selector_inference':False,
            'source_law':'Each geometric split block is 2*T(A\') with i_p A\'=B/2. Forward rotor gives 2^(d+1)*T(A\').',
            'common_integer_source_scale':32768,'entries':entries,
            'scope':'Raw common-A\' h7 geometric q1/q3/q5/q7 target rows only. Extra q1 theta18 copy1 and complete h6 correction N6+sN4+s²N2+s³N0 remain open.',
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (JETS,FULL,fock.GAMMA,fock.PBW)}}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),[(e['q'],e['unit_terms']) for e in entries])

if __name__=='__main__':main()
