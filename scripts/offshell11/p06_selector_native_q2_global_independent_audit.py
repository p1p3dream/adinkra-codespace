#!/usr/bin/env python3
"""Independent bit-action replay of the full native q2 unit-Fock identity."""
import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
INPUT=BASE/'actual-image-selector-native-q2-unit-global-identity.json'
OUT=BASE/'actual-image-selector-native-q2-global-independent-audit.json'
GAMMA=ROOT/'results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin'

def act(label,state):
    bit=label if label<16 else 31-label
    if bool(state&(1<<bit)) != (label<16):return None
    parity=(state&((1<<bit)-1)).bit_count()&1
    factor=-1 if parity else 1
    if label<16:
        metric=1 if (((bit&21).bit_count()+bit.bit_count())&1) else -1
        factor*=2*metric
    return state^(1<<bit),factor

def main():
    import numpy as np
    raw=np.frombuffer(GAMMA.read_bytes(),dtype='<i2',count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    h=np.eye(32,dtype=np.int64)+raw[0]@(raw[1]+raw[6])
    columns=[[(i,int(h[i,j])) for i in range(32) if h[i,j]] for j in range(32)]
    assert all(len(c)==2 for c in columns)
    zero=nonzero=0
    for state in range(65536):
        row=defaultdict(int)
        for a in range(16):
            c=-1 if (a&5).bit_count()&1 else 1
            for j,x in columns[a]:
                first=act(j,state)
                if first is None:continue
                mid,u=first
                for k,y in columns[31-a]:
                    second=act(k,mid)
                    if second is None:continue
                    target,v=second
                    row[target]+=c*x*y*u*v
        assert all(v%2==0 for v in row.values())
        row={k:v//2 for k,v in row.items() if v}
        charge=-sum((-1 if (b.bit_count()&1) else 1) for b in range(16) if state>>b&1)
        assert row==({state:2*charge} if charge else {}),(state,row,charge)
        zero+=charge==0;nonzero+=charge!=0
    expected=json.loads(INPUT.read_text())
    assert (zero,nonzero)==(expected['zero_charge_states'],expected['nonzero_charge_states'])
    receipt={'schema':'p06-selector-native-q2-global-independent-audit-v1','passed':True,
             'producer_sha256':hashlib.sha256(INPUT.read_bytes()).hexdigest(),
             'unit_states_checked':65536,'zero_charge_states':zero,'nonzero_charge_states':nonzero,
             'off_diagonal_entries':0,
             'scope':'Independent direct bit-action replay of all H(r),H(t) products with separate Clifford metric implementation. Certifies native q2 to archived 2q; B8 polynomial coefficients are a separate input.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(hashlib.sha256(OUT.read_bytes()).hexdigest(),zero,nonzero)

if __name__=='__main__':main()
