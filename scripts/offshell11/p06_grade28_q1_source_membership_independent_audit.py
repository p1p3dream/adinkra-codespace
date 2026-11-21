#!/usr/bin/env python3
"""Independent theta30 cyclic adapter and sparse M/N receipt audit."""
import hashlib
import json
import struct
from collections import Counter
from itertools import combinations
from pathlib import Path

import numpy as np
import p06_fourform_source_hom_exact_independent_audit as character
from p06_curvature_fourform_grade26_hom_independent import fixture

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
SOURCE=P06/'actual-image-curvature-fourform-grade28-q1-theta30-longitudinal.bin'
SOURCE_REPORT=P06/'actual-image-curvature-fourform-grade28-q1-longitudinal-source.json'
NO_GO=P06/'actual-image-curvature-fourform-grade28-regular-g4-source-no-go.json'
MUTANT=P06/'actual-image-curvature-fourform-grade28-q1-theta30-longitudinal-mutation.bin'
RUN=P06/'curvature-fourform-grade28-q1-longitudinal-stream-v1'
GAMMA=ROOT/'results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin'
OUT=P06/'actual-image-curvature-fourform-grade28-q1-source-membership-independent-audit.json'

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def reverse(mask):return int(f'{mask:032b}'[::-1],2)
def metric(i):return 1 if ((i&21).bit_count()+i.bit_count())&1 else -1

def source_records(path):
    blob=path.read_bytes();assert blob[:8]==b'P06PSGH1'
    count=struct.unpack_from('<I',blob,8)[0]
    assert len(blob)==12+12*count
    return dict(struct.unpack_from('<Iq',blob,12+12*i) for i in range(count))

def stream(path):
    blob=path.read_bytes();assert blob[:8]==b'P06GAV1\0'
    cells,grade=struct.unpack_from('<II',blob,8)
    assert cells==1639960 and grade==2
    at=16;groups=[]
    for _ in range(4):
        count=struct.unpack_from('<I',blob,at)[0];at+=4
        group={}
        for _ in range(count):
            cell,value=struct.unpack_from('<Iq',blob,at);at+=12
            assert cell not in group and value and cell<cells
            group[cell]=value
        groups.append(group)
    assert at==len(blob)
    return groups

def main():
    report=json.loads(SOURCE_REPORT.read_text());assert report['passed']
    no_go=json.loads(NO_GO.read_text());assert no_go['passed']
    form=Counter()
    for choice in combinations(range(11),4):
        weight=character.ZERO
        for index in choice:weight=character.add(weight,character.V[index])
        form[weight]+=1
    shifts=character.rho_shifts()
    hom=[]
    for q in range(3):
        source=character.tensor(character.symmetric(q),form)
        target=fixture(28+2*q)
        channels={}
        for label,copies in target.items():
            lam=character.highest(label)
            if lam is None:continue
            count=sum(z*source.get(character.add(lam,delta),0)
                      for delta,z in shifts.items())
            if count:channels[label]=count*copies
        hom.append(channels)
    assert hom==[{'00010':1},{'00100':1},{}]
    gamma=np.frombuffer(GAMMA.read_bytes(),dtype='<i2',count=11*32*32,
                        offset=72).astype(np.int64).reshape(11,32,32)
    c=np.zeros((32,32),dtype=np.int64)
    for i in range(32):c[i,31-i]=-1 if (i&21).bit_count()&1 else 1
    upper=8*gamma[6]@gamma[7]@gamma[8]@(-c)
    lower=c@gamma[1]@gamma[2]@gamma[3]
    assert np.array_equal(upper,-upper.T)
    assert np.array_equal(lower,-lower.T)
    pairing=sum(int(lower[i,j])*int(upper[i,j])
                for i in range(32) for j in range(i+1,32))
    assert pairing==16
    formal={(1<<i)|(1<<j):int(upper[i,j])
            for i in range(32) for j in range(i+1,32) if upper[i,j]}
    assert formal=={int(m):v for m,v in report['formal_records']}
    assert len(formal)==2 and all(m.bit_count()==2 for m in formal)
    # For the two Hodge-complemented labels the theta30 reversal parity
    # equals formal-degree-two reversal parity, both odd.
    def phase(mask):
        out=-1
        for i in range(32):
            if mask>>i&1:out*=metric(i if i<16 else 31-i)
        return out
    expected={reverse(m):value*phase(reverse(m)) for m,value in formal.items()}
    assert expected==source_records(SOURCE)=={6:8,9:-8}
    mutated=source_records(MUTANT)
    assert mutated=={6:9,9:-8}
    normal=stream(RUN/'q1-theta30.bin')
    mutant=stream(RUN/'q1-theta30-mutation.bin')
    for mode in ('replay','memcheck','synccheck'):
        assert sha(RUN/f'q1-theta30-{mode}.bin')==sha(RUN/'q1-theta30.bin')
        assert sha(RUN/f'q1-theta30-{mode}.json')==sha(RUN/'q1-theta30.json')
    for mode in ('memcheck','synccheck'):
        assert (RUN/f'q1-theta30-{mode}.log').read_text().strip().endswith('ERROR SUMMARY: 0 errors')
    saved=json.loads((RUN/'q1-theta30.json').read_text())
    assert saved['passed'] and saved['membership_nonzero']==[4,4,60608]
    assert [len(group) for group in normal][1:]==[4,4,60608]
    assert [len(group) for group in normal][0]==548
    assert normal[1][740788]==-31680 and normal[2][740788]==31680
    assert normal[3][13884]==-16640
    assert mutant[1][740788]==-35640 and mutant[3][13884]==-18720
    assert any(normal[i]!=mutant[i] for i in range(4))
    receipt={'schema':'p06-grade28-q1-source-membership-independent-audit-v1',
             'passed':True,'typed_formal_records':sorted(formal.items()),
             'theta30_payload_records':sorted(expected.items()),
             'B3Z3_pairing':pairing,
             'complete_grade28_Hom_by_q':hom,
             'stream_nonzero_counts':[len(group) for group in normal],
             'M_plus_witness':[740788,-31680],
             'M_minus_witness':[740788,31680],
             'N_old_witness':[13884,-16640],
             'four_mode_byte_identical':True,'sanitizer_errors':0,
             'source_mutation_detected':True,
             'scope':'The unique grade28 q1 theta30 regular-descending source fails C_plus and C_minus at p=z. This is a raw-source test; other grades, image-only descent and selector remain separate.',
             'input_sha256':{str(path.relative_to(ROOT)):sha(path)
                              for path in (SOURCE,SOURCE_REPORT,NO_GO,MUTANT,GAMMA,
                                           RUN/'q1-theta30.bin',RUN/'q1-theta30.json')}}
    OUT.write_text(json.dumps(receipt,sort_keys=True,indent=2)+'\n')
    print(OUT,sha(OUT))
if __name__=='__main__':main()
