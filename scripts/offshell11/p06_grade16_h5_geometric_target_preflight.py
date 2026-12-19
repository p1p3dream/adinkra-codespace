#!/usr/bin/env python3
"""Exact common-parameter grade16 h5 geometric target rows."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

import p06_grade16_h3_hook_target_preflight as gate
import p06_grade24_h3_f1_probe as base
from p06_curvature_fourform_grade24_selector_weight_preflight import form_source,sign,wedge_l
from p06_selector_exterior_block_rotor import transform

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
JETS=P06/'actual-image-curvature-fourform-grade16-geometric-common-parameter-jets.json'
JOIN=P06/'actual-image-curvature-fourform-grade16-full13-stream-rank.json'
OUT=P06/'actual-image-curvature-fourform-grade16-h5-geometric-target-preflight.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def lift(src,power):
    for divisor in range(1,power+1):src=wedge_l(src,divisor)
    return src

def main():
    jets=json.loads(JETS.read_text());joined=json.loads(JOIN.read_text())
    assert jets['passed'] and joined['passed']
    gamma=np.frombuffer(base.GAMMA.read_bytes(),dtype='<i2',count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    charge=np.zeros((32,32),dtype=np.int64)
    for i in range(32):charge[i,31-i]=sign(i)
    v4=form_source(gamma,charge,(6,7,8,9),16)
    assert v4=={(1<<30)|(1<<31):-16}
    forward=np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])
    pbw=base.load_pbw();inverse={state:index for index,state in enumerate(pbw[0])}
    entries=[]
    for name,power,degree in (('q2',5,12),('q4',3,8),('q6',1,4)):
        split=lift(v4,power)
        assert len(split)=={12:2002,8:364,4:14}[degree]
        # Saved geometric law gives 2*T(A'). Forward rotor gives 2^d
        # times that law, so every raw column represents 2^(d+1)*T(A').
        unit=transform(split,forward)
        prepared=base.terms(sorted(unit.items()))
        rows={}
        for inp in (54817,5864,6169,27031,5737,49769):
            after,image,checks=gate.action(prepared,sorted(unit.items()),pbw,inverse,inp)
            rows[str(inp)]={'after_T_support':len(after),'F_T_right_r':[[k,v] for k,v in sorted(image.items())],
                            'direct_term_checks':checks}
        entries.append({'name':name,'formal_degree':degree,'split_terms':len(split),'unit_terms':len(unit),
                        'raw_integer_source_scale':2**(degree+1),
                        'factor_to_common_integer_scale_8192':8192//(2**(degree+1)),
                        'rows':rows})
    result={'schema':'p06-grade16-h5-geometric-target-preflight-v1','passed':True,
            'valid_selector_inference':False,
            'scope':'Raw h5 Fhat*T*right-r geometric target rows on common A\'. No N4+sN2+s²N0 correction comparison or full-kernel selector claim.',
            'entries':entries,
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (JETS,JOIN,base.GAMMA,base.PBW)}}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),[(e['name'],e['unit_terms']) for e in entries])

if __name__=='__main__':main()
