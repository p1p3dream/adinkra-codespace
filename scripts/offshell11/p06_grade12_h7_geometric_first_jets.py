#!/usr/bin/env python3
"""Exact common-parameter first h7 geometric four-form source blocks."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as base
from p06_curvature_fourform_grade24_selector_weight_preflight import form_source,sign,wedge_l

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
GEO=P06/'actual-image-curvature-fourform-grade12-geometric-manifest.json'
OUT=P06/'actual-image-curvature-fourform-grade12-h7-geometric-first-jets.json'


def sha(path:Path)->str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def lift(state:dict[int,int],power:int)->dict[int,int]:
    for divisor in range(1,power+1):state=wedge_l(state,divisor)
    return state


def main()->None:
    manifest=json.loads(GEO.read_text());assert manifest['passed']
    blob=base.GAMMA.read_bytes();assert blob[:8]==b'SQPGATE1'
    gamma=np.frombuffer(blob,dtype='<i2',count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    charge=np.zeros((32,32),dtype=np.int64)
    for i in range(32):charge[i,31-i]=sign(i)
    v4=form_source(gamma,charge,(6,7,8,9),16)
    assert v4=={(1<<30)|(1<<31):-16}
    entries=[]
    for q,power,s_power in ((2,7,0),(4,5,1),(6,3,2),(8,1,3)):
        name=f'q{q}-theta{12+2*q}-00010'
        source=lift(v4,power)
        assert all(v%2==0 for v in source.values())
        # The longitudinal CUDA column is not the direct split-frame Lefschetz
        # normalization. The exact cyclic/rotor bridge is -2^power on every cell.
        factor=-(1<<power)
        actual={m:factor*(v//2) for m,v in source.items()}
        degree=20-2*q;N=9-q
        assert all(m.bit_count()==degree and (m&65535).bit_count()==N for m in actual)
        exponent=q-1+N-degree//2
        assert exponent//2==s_power and N+exponent==7
        path=P06/f'actual-image-curvature-fourform-grade12-{name}-common-h7-split.bin'
        path.write_bytes(b'P06H12J7'+struct.pack('<I',len(actual))+
                         b''.join(struct.pack('<Iq',m,v) for m,v in sorted(actual.items())))
        entries.append({'name':name,'q':q,'formal_degree':degree,'radical_degree':N,
                        's_order':s_power,'height':7,'L_power':power,
                        'physical_to_GPU_map_scale':factor,
                        'split_support':len(actual),'first_cell':list(min(actual.items())),
                        'split_payload':str(path.relative_to(ROOT)),'split_payload_sha256':sha(path)})
    assert [x['name'] for x in entries]==['q2-theta16-00010','q4-theta20-00010',
                                          'q6-theta24-00010','q8-theta28-00010']
    receipt={'schema':'p06-grade12-h7-geometric-first-jets-v1','passed':True,
             'common_parameter':"A'=w1 wedge B, B=v2 wedge v3 wedge v4, p=v1+s w1, i_p A'=B/2",
             'entries':entries,
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (GEO,base.GAMMA)},
             'scope':'Four geometric first h7 blocks in the normalized CUDA column coordinates. Exact all-cell cyclic/rotor bridge is -2^L times the direct divided Lefschetz common-parameter source. Extra q2 copies, q4/q6 later jets, Fhat target and correction remain separate.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),[(e['name'],e['split_support']) for e in entries])


if __name__=='__main__':main()
