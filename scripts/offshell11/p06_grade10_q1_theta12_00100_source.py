#!/usr/bin/env python3
"""Primitive grade-ten q1 theta12 00100 regular longitudinal source."""
from __future__ import annotations

import hashlib
import json
import struct
import sys
from pathlib import Path

from p06_grade12_cyclic_generic import to_cuda
from p06_grade20_q3_20100_cyclic_payload import weight
from p06_psi_gamma_traceless_highest import source_step

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'scripts'))
from generate_level18_direct_kernels import half_groups,highest,weight_basis

P06=ROOT/'docs/11d-offshell-work/P06'
ARCHIVE=ROOT/'data/eleven_dimensional_spinor_bridge/level12_00100_highest_weight_kernel.i16le'
OUT=P06/'actual-image-curvature-fourform-grade10-q1-theta12-00100-source.json'
PAYLOAD=P06/'actual-image-curvature-fourform-grade10-q1-theta12-00100-longitudinal.bin'


def sha(p:Path)->str:return hashlib.sha256(p.read_bytes()).hexdigest()


def main()->None:
    basis=weight_basis(12,highest('00100'),half_groups(0),half_groups(16))
    blob=ARCHIVE.read_bytes();assert len(blob)==2*len(basis)
    values=struct.unpack('<'+'h'*len(basis),blob)
    source={mask:int(value) for mask,value in zip(basis,values) if value}
    assert source and all(not source_step(source,r,True) for r in range(5))
    assert all(weight(mask)==(2,2,2,0,0) and mask.bit_count()==12 for mask in source)
    payload,phase=to_cuda(source,12)
    assert len(payload)==len(source) and all(mask.bit_count()==20 for mask in payload)
    PAYLOAD.write_bytes(b'P06PSGH1'+struct.pack('<I',len(payload))+
                        b''.join(struct.pack('<Iq',mask,value) for mask,value in sorted(payload.items())))
    report={'schema':'p06-grade10-q1-theta12-00100-source-v1','passed':True,
            'regular_source_domain':'Lambda3(V), composed with i_p A',
            'weight_space_columns':len(basis),'source_support':len(source),
            'five_highest_raising_checks':True,'cyclic_phase':phase,
            'formal_degree':20,'payload':str(PAYLOAD.relative_to(ROOT)),
            'payload_sha256':sha(PAYLOAD),
            'input_sha256':{str(ARCHIVE.relative_to(ROOT)):sha(ARCHIVE)},
            'scope':'One primitive q1 theta12 00100 exact highest/cyclic longitudinal line. Physical field normalization, C_sigma, Fhat and selector remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),len(source),phase)


if __name__=='__main__':main()
