#!/usr/bin/env python3
"""Independent θ26-to-formal cyclic adapter audit with older controls."""

import hashlib
import json
import struct
from pathlib import Path

from p06_psi_gamma_traceless_highest import WEIGHTS

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
SOURCE=BASE/'actual-image-curvature-fourform-grade20-q3-20100-longitudinal.bin'
TARGET=BASE/'actual-image-curvature-fourform-grade20-q3-20100-cyclic-gpu.bin'
REPORT=BASE/'actual-image-curvature-fourform-grade20-q3-20100-cyclic-gpu.json'
CONTROL_10002=BASE/'actual-image-curvature-fourform-grade24-10002-transverse.bin'
CONTROL_Q1=BASE/'actual-image-curvature-fourform-grade20-q1-theta22-longitudinal.bin'
OUT=BASE/'actual-image-curvature-fourform-grade20-q3-20100-cyclic-independent-audit.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def reverse(mask):
    out=0
    for i in range(32):out|=((mask>>i)&1)<<(31-i)
    return out

def charge_sign(i):return -1 if (i&21).bit_count()%2 else 1

def metric(i):
    a=i if i<16 else 31-i
    return 1 if ((a&21).bit_count()+a.bit_count())%2 else -1

def weight(mask):
    return tuple(sum(WEIGHTS[i][a] for i in range(32) if mask>>i&1) for a in range(5))

def read(path,magic):
    blob=path.read_bytes();assert blob[:8]==magic
    n=struct.unpack_from('<I',blob,8)[0]
    assert len(blob)==12+12*n
    vals=dict(struct.unpack_from('<Iq',blob,12+12*j) for j in range(n))
    assert len(vals)==n
    return vals

def phases(input_mask):
    formal=reverse(input_mask);k=formal.bit_count()
    bridge=-1 if (sum(i for i in range(32) if formal>>i&1)+k*(k+1)//2)%2 else 1
    for i in range(32):
        if formal>>i&1:bridge*=charge_sign(i)
    adapter=-1 if (k*(k-1)//2)%2 else 1
    for i in range(32):
        if input_mask>>i&1:adapter*=metric(i)
    return bridge,adapter

def main():
    assert not (BASE/'actual-image-curvature-fourform-grade20-q3-20100-longitudinal-psgh.bin').exists()
    source=read(SOURCE,b'P06G3LD1')
    payload=read(TARGET,b'P06PSGH1')
    report=json.loads(REPORT.read_text())
    assert report['passed'] and report['payload_sha256']==sha(TARGET)
    assert len(source)==len(payload)==1118
    assert all(m.bit_count()==26 and weight(m)==(2,2,2,0,0) for m in source)
    expected={};phase_counts={}
    first=None
    for mask,c in source.items():
        opposite=reverse(mask)
        weyl=-1
        for i in range(32):
            if mask>>i&1:weyl*=charge_sign(i)
        raised_input=opposite^0xffffffff
        assert raised_input.bit_count()==6
        assert weight(opposite)==(-2,-2,-2,0,0)
        bridge,adapter=phases(raised_input)
        phase=bridge*adapter
        phase_counts[phase]=phase_counts.get(phase,0)+1
        expected[raised_input]=c*weyl*phase
        if first is None:first=[opposite,raised_input,reverse(raised_input),c*weyl,phase,c*weyl*phase]
    assert expected==payload and phase_counts=={-1:1118}
    assert first==report['first_coordinate']
    # Sealed θ28 10002 used the same top bridge, but formal degree four.
    control=read(CONTROL_10002,b'P06PSGH1')
    assert len(control)==44 and all(m.bit_count()==4 for m in control)
    assert {phases(m)[0]*phases(m)[1] for m in control}=={1}
    # The ordinary q1 θ22 source uses only the CUDA reversal/metric adapter.
    # Its 2,002 degree-ten masks round-trip under the involutive sign map.
    q1=read(CONTROL_Q1,b'P06PSGH1')
    assert len(q1)==2002 and all(m.bit_count()==10 for m in q1)
    recovered={reverse(m):c*phases(m)[1] for m,c in q1.items()}
    roundtrip={reverse(m):c*phases(reverse(m))[1] for m,c in recovered.items()}
    assert roundtrip==q1
    # One wrong Weyl sign is detected at that exact target mask.
    mutated=dict(expected);first_mask=min(mutated);mutated[first_mask]=-mutated[first_mask]
    assert mutated!=payload and mutated[first_mask]!=payload[first_mask]
    result={'schema':'p06-grade20-q3-cyclic-independent-audit-v1','passed':True,
            'theta26_source_terms':len(source),'formal_degree':6,
            'all_mask_exact_match':True,'phase_counts':phase_counts,
            'first_coordinate':first,
            'theta28_10002_control_terms':len(control),'theta28_phase_products':[1],
            'q1_theta22_roundtrip_terms':len(q1),'wrong_weyl_sign_mutation_detected':True,
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (SOURCE,TARGET,REPORT,CONTROL_10002,CONTROL_Q1)},
            'scope':'Exact all-mask cyclic/contragredient adapter check only. No q3 C_sigma or Fhat claim.'}
    OUT.write_text(json.dumps(result,sort_keys=True,indent=2)+'\n')
    print(OUT,sha(OUT))

if __name__=='__main__':main()
