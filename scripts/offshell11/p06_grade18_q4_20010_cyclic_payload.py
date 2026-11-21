#!/usr/bin/env python3
"""Contragredient theta26 20010 D5 120 to exact cyclic GPU source."""
import hashlib
import json
import struct
from pathlib import Path

from p06_curvature_fourform_theta28_scalar_gate import sign
from p06_psi_gamma_traceless_highest import WEIGHTS,source_step

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
SOURCE=P06/'actual-image-curvature-fourform-grade18-q4-theta26-20010-longitudinal.bin'
PROOF=P06/'actual-image-curvature-fourform-grade18-q4-theta26-20010-longitudinal.json'
OUT=P06/'actual-image-curvature-fourform-grade18-q4-theta26-20010-cyclic-gpu.bin'
RECEIPT=P06/'actual-image-curvature-fourform-grade18-q4-theta26-20010-cyclic-gpu.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rev(mask):return int(f'{mask:032b}'[::-1],2)
def metric(a):return 1 if ((a&21).bit_count()+a.bit_count())&1 else -1
def weight(mask):return tuple(sum(WEIGHTS[i][a] for i in range(32) if mask>>i&1) for a in range(5))

def main():
    proof=json.loads(PROOF.read_text())
    assert proof['passed'] and proof['payload_sha256']==sha(SOURCE)
    raw=SOURCE.read_bytes();assert raw[:8]==b'P06G18L1'
    n,=struct.unpack_from('<I',raw,8)
    assert len(raw)==12+12*n
    source=dict(struct.unpack_from('<Iq',raw,12+12*i) for i in range(n))
    assert len(source)==n and all(m.bit_count()==26 and weight(m)==(2,2,2,0,0) for m in source)
    opposite={}
    for mask,value in source.items():
        factor=-1 # theta26 reversal: (-1)^(26*25/2)
        for i in range(32):
            if mask>>i&1:factor*=sign(i)
        opposite[rev(mask)]=factor*value
    assert all(weight(mask)==(-2,-2,-2,0,0) for mask in opposite)
    assert all(not source_step(opposite,r,False) for r in range(4))
    gpu={};phases=set()
    for theta_mask,value in opposite.items():
        input_mask=theta_mask ^ 0xFFFFFFFF
        formal=rev(input_mask)
        degree=formal.bit_count()
        assert degree==6
        bridge=-1 if (sum(i for i in range(32) if formal>>i&1)+degree*(degree+1)//2)&1 else 1
        for i in range(32):
            if formal>>i&1:bridge*=sign(i)
        adapter=-1 if (degree*(degree-1)//2)&1 else 1
        for i in range(32):
            if input_mask>>i&1:adapter*=metric(i if i<16 else 31-i)
        phase=bridge*adapter;phases.add(phase)
        gpu[input_mask]=phase*value
    assert len(gpu)==n and phases=={-1}
    OUT.write_bytes(b'P06PSGH1'+struct.pack('<I',n)+b''.join(struct.pack('<Iq',m,v) for m,v in sorted(gpu.items())))
    receipt={'schema':'p06-grade18-q4-20010-cyclic-v1','passed':True,
             'theta_degree':26,'formal_degree':6,'payload_terms':n,
             'cyclic_phase_products':sorted(phases),'first_cell':list(min(gpu.items())),
             'payload':str(OUT.relative_to(ROOT)),'payload_sha256':sha(OUT),
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (SOURCE,PROOF)},
             'scope':'Typed q4 theta26 20010 longitudinal source with free overall Hom scale. No C_sigma/Fhat or selector claim.'}
    RECEIPT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(RECEIPT,sha(RECEIPT),n)
if __name__=='__main__':main()
