#!/usr/bin/env python3
"""Independent field and all-mask cyclic replay of q5 40100 high hook."""
from __future__ import annotations

import hashlib
import json
import math
import struct
from collections import defaultdict
from pathlib import Path

from p06_grade12_cyclic_generic import to_cuda
from p06_grade18_q4_20010_longitudinal_export import field_step,field_combine,field_pair,fifth
from p06_grade20_q3_20100_cyclic_payload import weight
from p06_psi_gamma_traceless_highest import source_step

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
FIELD=P06/'actual-image-curvature-fourform-grade12-q5-theta22-40100-aux-field-seed.json'
SOURCE=P06/'actual-image-curvature-fourform-grade12-q5-theta22-40100-aux-longitudinal.json'
OUT=P06/'actual-image-curvature-fourform-grade12-q5-theta22-40100-independent-audit.json'


def sha(path:Path)->str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main()->None:
    field_doc=json.loads(FIELD.read_text());source_doc=json.loads(SOURCE.read_text())
    assert field_doc['passed'] and source_doc['passed']
    assert source_doc['field_seed_sha256']==sha(FIELD)
    paths=[tuple(p) for p in field_doc['field_D5_paths']]
    coeff=field_doc['field_D5_path_coefficients']
    assert len(paths)==len(coeff)==114
    abstract_seed={((0,0,0,0),(0,1,2)):1}
    assert all(not field_step(abstract_seed,r,True) for r in range(5))
    abstract_cols=[]
    for path in paths:
        state=abstract_seed
        for root in path:state=field_step(state,root,False)
        abstract_cols.append(state)
    abstract=field_combine(abstract_cols,coeff)
    assert abstract and all(not field_step(abstract,r,True) for r in range(4))
    assert not fifth(abstract,field_step)
    coordinate=abstract.get(((5,5,5,5),(0,1,2)),0)
    pairing,_=field_pair(abstract,((5,5,5,5),(0,1,2)))
    assert coordinate==field_doc['physical_coordinate']==8064
    assert str(pairing)==field_doc['opposite_invariant_pairing']=='1008'
    highest_path=ROOT/field_doc['theta22_highest_payload']
    assert sha(highest_path)==field_doc['theta22_highest_sha256']
    blob=highest_path.read_bytes();assert blob[:8]==b'P06G12H1'
    n=struct.unpack_from('<I',blob,8)[0]
    assert len(blob)==12+12*n==756
    seed=dict(struct.unpack_from('<Iq',blob,12+12*i) for i in range(n))
    assert n==62 and all(m.bit_count()==22 for m in seed)
    assert all(not source_step(seed,r,True) for r in range(5))
    image=defaultdict(int)
    for path,c in zip(paths,coeff):
        if not c:continue
        state=seed
        for root in path:state=source_step(state,root,False)
        for mask,value in state.items():image[mask]+=c*value
    image={m:v for m,v in image.items() if v}
    assert len(image)==source_doc['D5_source_support']==57334
    assert all(weight(m)==(2,2,2,0,0) and m.bit_count()==22 for m in image)
    assert all(not source_step(image,r,True) for r in range(4))
    assert not fifth(image,source_step)
    divisor=math.gcd(*image.values())
    assert divisor==source_doc['D5_source_divisor']==192
    image={m:v//divisor for m,v in image.items()}
    gpu,phases=to_cuda(image,22)
    assert phases==source_doc['cyclic_phase']==[-1]
    payload=ROOT/source_doc['payload']
    expected=b'P06PSGH1'+struct.pack('<I',len(gpu))+b''.join(
        struct.pack('<Iq',m,v) for m,v in sorted(gpu.items()))
    assert payload.read_bytes()==expected and sha(payload)==source_doc['payload_sha256']
    report={'schema':'p06-grade12-q5-theta22-40100-independent-audit-v1','passed':True,
            'field_coordinate':coordinate,'field_pairing':str(pairing),
            'theta22_highest_support':len(seed),'D5_source_support':len(image),
            'D5_divisor':divisor,'cyclic_phase':phases,
            'all_payload_masks_exact':len(gpu),'payload_sha256':sha(payload),
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (FIELD,SOURCE)},
            'scope':'Independent exact field projection, 114-path theta22 D5 descendant and byte-exact cyclic payload replay for one grade12 40100 source. No C_sigma/Fhat/selector inference.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),len(image))


if __name__=='__main__':main()
