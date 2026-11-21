#!/usr/bin/env python3
"""Two primitive grade10 q4 theta18 30100 longitudinal source copies."""
from __future__ import annotations

import hashlib
import json
import math
import struct
import sys
from collections import defaultdict
from pathlib import Path

from p06_grade12_cyclic_generic import to_cuda
from p06_grade18_q4_20010_longitudinal_export import fifth
from p06_grade20_q3_20100_cyclic_payload import weight
from p06_psi_gamma_traceless_highest import source_step

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'scripts'))
from generate_level18_direct_kernels import half_groups,highest,weight_basis

P06=ROOT/'docs/11d-offshell-work/P06'
HIGHEST=P06/'actual-image-curvature-fourform-grade10-q4-theta18-30100-highest-preflight.json'
FIELD=P06/'actual-image-curvature-fourform-grade14-q4-theta22-30100-source.json'
OUT=P06/'actual-image-curvature-fourform-grade10-q4-theta18-30100-copies.json'


def sha(path:Path)->str:return hashlib.sha256(path.read_bytes()).hexdigest()


def read_highest(path:Path,basis:list[int])->dict[int,int]:
    blob=path.read_bytes();assert blob[:8]==b'P06G10H1'
    count,width=struct.unpack_from('<II',blob,8)
    assert count==len(basis) and width in (2,4) and len(blob)==16+count*width
    values=struct.unpack_from('<'+('h' if width==2 else 'i')*count,blob,16)
    return {mask:int(value) for mask,value in zip(basis,values) if value}


def main()->None:
    highest_receipt,field=[json.loads(p.read_text()) for p in (HIGHEST,FIELD)]
    assert highest_receipt['passed'] and highest_receipt['highest_dimension']==2
    assert field['passed'] and field['opposite_invariant_pairing']=='-9'
    paths=[tuple(x) for x in field['D5_paths']]
    coeffs=field['integer_path_coefficients']
    assert len(paths)==len(coeffs)==35
    basis=weight_basis(18,highest('30100'),half_groups(0),half_groups(16))
    assert len(basis)==12292
    entries=[];states=[]
    for source_entry in highest_receipt['entries']:
        copy=source_entry['copy'];source=ROOT/source_entry['payload']
        assert sha(source)==source_entry['payload_sha256']
        seed=read_highest(source,basis)
        assert len(seed)==source_entry['support']
        assert all(not source_step(seed,root,True) for root in range(5))
        state=defaultdict(int)
        for path,c in zip(paths,coeffs):
            if not c:continue
            descendant=seed
            for root in path:descendant=source_step(descendant,root,False)
            for mask,value in descendant.items():state[mask]+=c*value
        state={mask:value for mask,value in state.items() if value}
        assert state and all(not source_step(state,root,True) for root in range(4))
        assert not fifth(state,source_step)
        assert all(weight(mask)==(2,2,2,0,0) and mask.bit_count()==18 for mask in state)
        divisor=math.gcd(*state.values());state={mask:value//divisor for mask,value in state.items()}
        states.append(state)
        positive=P06/f'actual-image-curvature-fourform-grade10-q4-theta18-30100-copy{copy}-positive-D5.bin'
        positive.write_bytes(b'P06G10L1'+struct.pack('<I',len(state))+
                             b''.join(struct.pack('<Iq',mask,value) for mask,value in sorted(state.items())))
        formal,phase=to_cuda(state,18)
        assert all(mask.bit_count()==14 for mask in formal)
        payload=P06/f'actual-image-curvature-fourform-grade10-q4-theta18-30100-copy{copy}-longitudinal.bin'
        payload.write_bytes(b'P06PSGH1'+struct.pack('<I',len(formal))+
                            b''.join(struct.pack('<Iq',mask,value) for mask,value in sorted(formal.items())))
        entries.append({'copy':copy,'highest_payload_sha256':sha(source),
                        'highest_support':len(seed),'D5_support':len(state),
                        'D5_divisor':divisor,'formal_degree':14,'cyclic_phase':phase,
                        'positive_D5':str(positive.relative_to(ROOT)),
                        'positive_D5_sha256':sha(positive),
                        'payload':str(payload.relative_to(ROOT)),
                        'payload_sha256':sha(payload)})
        print('copy',copy,len(state),divisor,flush=True)
    a,b=states
    first=next(mask for mask in sorted(set(a)|set(b)) if a.get(mask,0) or b.get(mask,0))
    second=next(mask for mask in sorted(set(a)|set(b))
                if a.get(first,0)*b.get(mask,0)-b.get(first,0)*a.get(mask,0))
    determinant=a.get(first,0)*b.get(second,0)-b.get(first,0)*a.get(second,0)
    assert determinant
    report={'schema':'p06-grade10-q4-theta18-30100-two-copy-v1','passed':True,
            'source_domain':'H3(V) tensor Lambda3(V), then U composed with i_p',
            'field_pairing':'-9','D5_path_count':35,
            'weight_space_columns':len(basis),'entries':entries,
            'independence_witness':{'masks':[first,second],
                                    'rows':[[a.get(first,0),b.get(first,0)],
                                            [a.get(second,0),b.get(second,0)]],
                                    'determinant':determinant},
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (HIGHEST,FIELD)},
            'scope':'Two exact primitive q4 theta18 30100 D5 and cyclic longitudinal lines. Common null jets, C_sigma, Fhat and selector remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),determinant,flush=True)


if __name__=='__main__':main()
