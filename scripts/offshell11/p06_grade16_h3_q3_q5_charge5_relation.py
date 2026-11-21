#!/usr/bin/env python3
"""All-column charge -5 comparison of two grade16 h3 hook targets."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

import p06_grade16_h3_hook_target_preflight as gate
import p06_grade24_h3_f1_probe as base
from p06_selector_exterior_block_rotor import transform

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
SOURCE=gate.OUT
OUT=P06/'actual-image-curvature-fourform-grade16-h3-q3-q5-charge5-relation.json'

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    receipt=json.loads(SOURCE.read_text());assert receipt['passed']
    raw=base.GAMMA.read_bytes()
    gamma=np.frombuffer(raw,dtype='<i2',count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    forward=np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])
    sources=[]
    for entry in (receipt['entries'][0],receipt['entries'][2]):
        path=ROOT/entry['split_payload'];assert sha(path)==entry['split_sha256']
        unit=transform(gate.read(path),forward)
        records=sorted(unit.items())
        sources.append((base.terms(records),records))
    pbw=base.load_pbw();inverse={state:index for index,state in enumerate(pbw[0])}
    states=[state for state in range(65536) if base.charge(state)==-5]
    assert len(states)==560
    nonzero=0;cells=0;first=None
    digest=hashlib.sha256()
    for state in states:
        _,q3,_=gate.action(*sources[0],pbw,inverse,state)
        _,q5,_=gate.action(*sources[1],pbw,inverse,state)
        assert set(q3)==set(q5),(state,'support')
        for output in sorted(q3):
            assert q3[output]==720*q5[output],(state,output,q3[output],q5[output])
            digest.update(f'{state},{output},{q3[output]},{q5[output]};'.encode())
            cells+=1
            if first is None:first=[state,output,q3[output],q5[output]]
        if q3:nonzero+=1
    result={'schema':'p06-grade16-h3-q3-q5-charge5-relation-v1','passed':True,
            'valid_selector_inference':False,'charge_minus5_input_columns':len(states),
            'nonzero_input_columns':nonzero,'nonzero_output_cells':cells,
            'raw_integer_scale_ratio_q3_to_q5':720,
            'common_1024_integer_scale_ratio_q3_to_q5':45,
            'first_nonzero_cell':first,'comparison_stream_sha256':digest.hexdigest(),
            'scope':'Exact entire charge -5 Fock input block comparison on common A\'. This is not an all-charge operator identity or full selector quotient.',
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (SOURCE,base.PBW,base.GAMMA)}}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),nonzero,cells,digest.hexdigest())

if __name__=='__main__':main()
