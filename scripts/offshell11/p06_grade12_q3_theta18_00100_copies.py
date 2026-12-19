#!/usr/bin/env python3
"""Export both theta18 00100 copies, including the missing grade12 q3 line."""
from __future__ import annotations

import hashlib
import json
import struct
import sys
from pathlib import Path

from p06_grade14_q2_theta18_00010_copies import cyclic
from p06_psi_gamma_traceless_highest import source_step

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'scripts'))
from generate_level18_direct_kernels import half_groups,highest,weight_basis

P06=ROOT/'docs/11d-offshell-work/P06'
ARCHIVE=ROOT/'data/eleven_dimensional_spinor_bridge'
OUT=P06/'actual-image-curvature-fourform-grade12-q3-theta18-00100-copies.json'


def sha(path:Path)->str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_payload(path:Path)->dict[int,int]:
    blob=path.read_bytes();assert blob[:8]==b'P06PSGH1'
    n=struct.unpack_from('<I',blob,8)[0]
    assert len(blob)==12+12*n
    return dict(struct.unpack_from('<Iq',blob,12+12*i) for i in range(n))


def main()->None:
    basis=weight_basis(18,highest('00100'),half_groups(0),half_groups(16))
    entries=[];payloads=[]
    for copy in (1,2):
        archive=ARCHIVE/f'level18_00100_highest_weight_kernel_{copy}.i16le'
        raw=archive.read_bytes();assert len(raw)==2*len(basis)
        values=struct.unpack('<'+'h'*len(basis),raw)
        state={m:v for m,v in zip(basis,values) if v}
        assert state and all(not source_step(state,r,True) for r in range(5))
        payload,phases=cyclic(state)
        payloads.append(payload)
        path=P06/f'actual-image-curvature-fourform-grade12-q3-theta18-00100-copy{copy}-longitudinal.bin'
        path.write_bytes(b'P06PSGH1'+struct.pack('<I',len(payload))+
                         b''.join(struct.pack('<Iq',m,v) for m,v in sorted(payload.items())))
        entries.append({'copy':copy,'archive':str(archive.relative_to(ROOT)),
                        'archive_sha256':sha(archive),'source_support':len(state),
                        'payload_support':len(payload),'cyclic_phase':phases,
                        'formal_degree':14,'payload':str(path.relative_to(ROOT)),
                        'payload_sha256':sha(path),'first_theta':list(min(state.items())),
                        'first_cuda':list(min(payload.items()))})
    geometric_path=P06/'actual-image-curvature-fourform-grade12-q3-theta18-00100-longitudinal.bin'
    geometric=read_payload(geometric_path)
    ratios=[]
    for payload in payloads:
        first=next(iter(geometric))
        if set(geometric)==set(payload) and geometric[first]%payload[first]==0:
            factor=geometric[first]//payload[first]
            ratios.append(factor if geometric=={m:factor*v for m,v in payload.items()} else None)
        else:ratios.append(None)
    assert sum(x is not None for x in ratios)==1
    geometric_copy=next(i+1 for i,x in enumerate(ratios) if x is not None)
    other=3-geometric_copy
    witness=next((m,payloads[other-1][m]) for m in sorted(payloads[other-1])
                 if m not in payloads[geometric_copy-1])
    receipt={'schema':'p06-grade12-q3-theta18-00100-two-copy-v1','passed':True,
             'source_weight_basis_columns':len(basis),'entries':entries,
             'geometric_copy':geometric_copy,'geometric_equals_factor_times_copy':ratios[geometric_copy-1],
             'geometric_payload_sha256':sha(geometric_path),
             'independence_witness_cuda':list(witness),
             'source_relation':'q3 theta18 00100 is s times primitive q1 00100 at the field level, followed by an independent theta18 target embedding.',
             'scope':'Both archived theta18 00100 B5 highest copies as exact formal-degree14 longitudinal payloads; one independent nongeometric line beyond the grade12 geometric calibration. Physical Hom scale, C_sigma and selector remain open.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),geometric_copy,ratios,[len(x) for x in payloads])


if __name__=='__main__':main()
