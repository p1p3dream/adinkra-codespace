#!/usr/bin/env python3
"""Independent typed gamma/Lefschetz assembly of six grade18 geometric sources."""
import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
MANIFEST=P06/'actual-image-curvature-fourform-grade18-regular-manifest.json'
GAMMA=ROOT/'results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin'
OUT=P06/'actual-image-curvature-fourform-grade18-geometric-independent-audit.json'

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def reverse(mask):return int(f'{mask:032b}'[::-1],2)
def pair_sign(a):return -1 if (a&21).bit_count()&1 else 1
def metric(a):return 1 if ((a&21).bit_count()+a.bit_count())&1 else -1

def wedge(left,right):
    if left&right:return None,0
    crossing=sum((right&((1<<i)-1)).bit_count() for i in range(32) if left>>i&1)
    return left|right,(-1 if crossing&1 else 1)

def lift(source,power):
    work=source
    for divisor in range(1,power+1):
        out=defaultdict(int)
        for i in range(16):
            pair=(1<<i)|(1<<(31-i))
            for mask,value in work.items():
                target,sign=wedge(pair,mask)
                if target is not None:out[target]+=pair_sign(i)*sign*value
        assert all(value%divisor==0 for value in out.values())
        work={mask:value//divisor for mask,value in out.items() if value}
    return work

def main():
    report=json.loads(MANIFEST.read_text());assert report['passed'] and not report['complete_g18']
    g=np.frombuffer(GAMMA.read_bytes(),dtype='<i2',count=11*32*32,
                    offset=72).astype(np.int64).reshape(11,32,32)
    c=np.zeros((32,32),dtype=np.int64)
    for a in range(32):c[a,31-a]=pair_sign(a)
    z3=8*g[6]@g[7]@g[8]@(-c)
    z4=8*g[0]@g[6]@g[7]@g[8]@(-c)
    b3=c@g[1]@g[2]@g[3]
    b4=c@g[0]@g[1]@g[2]@g[3]
    def pairing(x,y):return sum(int(x[i,j]*y[i,j]) for i in range(32) for j in range(i+1,32))
    assert pairing(b3,z3)==16 and pairing(b4,z4)==-16
    assert pairing(b3,8*g[1]@g[2]@g[3]@(-c))==0
    bases=[]
    for matrix in (z3,z4):
        assert np.array_equal(matrix,-matrix.T)
        bases.append({(1<<i)|(1<<j):int(matrix[i,j])
                      for i in range(32) for j in range(i+1,32) if matrix[i,j]})
    assert [len(x) for x in bases]==[2,2]
    supports=[]
    for entry in report['available_geometric_columns']:
        q=entry['q'];theta=entry['theta_degree'];degree=entry['formal_degree']
        assert theta-2*q==18 and degree==32-theta
        power=(degree-2)//2
        expected=lift(bases[0 if entry['name'].endswith('00100') else 1],power)
        assert all(mask.bit_count()==degree for mask in expected)
        path=ROOT/entry['payload'];blob=path.read_bytes()
        assert blob[:8]==b'P06PSGH1' and sha(path)==entry['payload_sha256']
        count=struct.unpack_from('<I',blob,8)[0]
        assert count==len(expected)==entry['terms'] and len(blob)==12+12*count
        records=dict(struct.unpack_from('<Iq',blob,12+12*i) for i in range(count))
        decoded={}
        for mask,value in records.items():
            phase=-1 if (degree*(degree-1)//2)&1 else 1
            for i in range(32):
                if mask>>i&1:phase*=metric(i if i<16 else 31-i)
            decoded[reverse(mask)]=phase*value
        assert decoded==expected
        assert max(map(abs,expected.values()))==entry['max_abs']==8
        supports.append(len(expected))
    assert supports==[4004,2002,728,182,28,2]
    receipt={'schema':'p06-grade18-geometric-independent-audit-v1',
             'passed':True,'B3Z3':16,'B4Z4':-16,
             'wrong_variance_B3Z3':0,
             'payload_supports':supports,
             'all_mask_Lefschetz_and_cyclic_roundtrip':True,
             'grade_check':'theta-2q=18 for all six; formal degree=32-theta',
             'scope':'Six typed geometric regular-G4 source columns only. The q3/q4 hook columns, C_sigma rank and selector are untested here.',
             'input_sha256':{str(path.relative_to(ROOT)):sha(path) for path in (MANIFEST,GAMMA)}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(OUT,sha(OUT))
if __name__=='__main__':main()
