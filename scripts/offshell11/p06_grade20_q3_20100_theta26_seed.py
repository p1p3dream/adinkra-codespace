#!/usr/bin/env python3
"""Exact inverse-Lefschetz export of the unique theta26 20100 highest seed."""

import hashlib
import itertools
import json
import struct
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'scripts'))
from generate_level18_direct_kernels import half_groups,highest,weight_basis
from p06_psi_gamma_traceless_highest import WEIGHTS,source_step

BASE=ROOT/'data/eleven_dimensional_spinor_bridge'
OUT=ROOT/'docs/11d-offshell-work/P06'
RECEIPT=OUT/'actual-image-curvature-fourform-grade20-q3-20100-theta26-seed.json'
PAYLOAD=OUT/'actual-image-curvature-fourform-grade20-q3-20100-theta26-highest.bin'

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def wedge_sign(left,right):
    assert not left&right
    crossings=sum((right&((1<<a)-1)).bit_count() for a in range(32) if left>>a&1)
    return -1 if crossings%2 else 1

def lefschetz4_coefficient(output,source):
    available=[i for i in range(16) if output>>i&1 and output>>(31-i)&1]
    total=0
    for subset in itertools.combinations(available,4):
        left=sum((1<<i)|(1<<(31-i)) for i in subset)
        base=output^left
        value=source.get(base,0)
        if not value:continue
        sign=-1 if sum((i&21).bit_count() for i in subset)%2 else 1
        total+=sign*wedge_sign(left,base)*value
    return total

def main():
    left,right=half_groups(0),half_groups(16)
    source_basis=weight_basis(18,highest('20100'),left,right)
    target_basis=weight_basis(26,highest('20100'),left,right)
    assert len(source_basis)==60298 and len(target_basis)==70
    vectors=[];bindings={}
    for copy in (1,2,3):
        path=BASE/f'level18_20100_highest_weight_kernel_{copy}.i16le'
        blob=path.read_bytes();assert len(blob)==2*len(source_basis)
        values=struct.unpack('<'+'h'*len(source_basis),blob)
        state={mask:value for mask,value in zip(source_basis,values) if value}
        out={mask:value for mask in target_basis if (value:=lefschetz4_coefficient(mask,state))}
        assert all(not source_step(out,root,True) for root in range(5))
        assert all(mask.bit_count()==26 and tuple(sum(WEIGHTS[i][a] for i in range(32) if mask>>i&1)
                            for a in range(5))==highest('20100') for mask in out)
        vectors.append(out);bindings[str(path.relative_to(ROOT))]=sha(path)
    # The target theta26 inventory has one copy, so nonzero outputs must be
    # proportional. Verify this exactly rather than infer from character only.
    nonzero=[v for v in vectors if v]
    assert nonzero
    primitive=nonzero[0]
    factor=[]
    for v in vectors:
        if not v:factor.append('0');continue
        assert set(v)==set(primitive)
        anchor=min(primitive)
        from fractions import Fraction
        ratio=Fraction(v[anchor],primitive[anchor])
        assert all(Fraction(v[k],primitive[k])==ratio for k in primitive)
        factor.append(str(ratio))
    from math import gcd
    g=gcd(*[abs(v) for v in primitive.values()])
    primitive={k:v//g for k,v in primitive.items()}
    blob=bytearray(b'P06G3HW1'+struct.pack('<I',len(primitive)))
    for mask,value in sorted(primitive.items()):blob.extend(struct.pack('<Iq',mask,value))
    PAYLOAD.write_bytes(blob)
    receipt={'schema':'p06-grade20-q3-20100-theta26-highest-v1','passed':True,
             'source_level18_weight_basis':len(source_basis),
             'target_level26_weight_basis':len(target_basis),
             'lefschetz_power':'L^4/4!',
             'level18_copy_to_first_nonzero_ratios':factor,
             'target_support':len(primitive),
             'target_max_abs':max(map(abs,primitive.values())),
             'five_exact_raising_checks':True,
             'payload_path':str(PAYLOAD.relative_to(ROOT)),
             'payload_sha256':sha(PAYLOAD),
             'input_sha256':bindings,
             'scope':'Unique theta26 20100 highest source seed only. No field Clebsch, longitudinal evaluation, C_sigma or Fhat claim.'}
    RECEIPT.write_text(json.dumps(receipt,sort_keys=True,indent=2)+'\n')
    print(RECEIPT,sha(RECEIPT),receipt['target_support'],factor)

if __name__=='__main__':main()
