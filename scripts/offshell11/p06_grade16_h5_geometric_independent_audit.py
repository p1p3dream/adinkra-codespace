#!/usr/bin/env python3
"""Independent exact replay of the grade16 geometric h5 target matrix."""
from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_curvature_fourform_grade24_selector_weight_preflight import form_source,sign,wedge_l
from p06_grade20_q3_h3_selector_span import exterior_transform
from p06_selector_exterior_block_rotor import transform as block_transform

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
PRIMARY=P06/'actual-image-curvature-fourform-grade16-h5-geometric-target-preflight.json'
GEOMETRIC=P06/'actual-image-curvature-fourform-grade16-geometric-common-parameter-jets.json'
OUT=P06/'actual-image-curvature-fourform-grade16-h5-geometric-independent-audit.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def source_action(records,state):
    prepared=fock.terms(records)
    out=defaultdict(int)
    for start,coef in right_q.right_charge_input(state).items():
        for target,value in fock.source_action(start,prepared).items():out[target]+=coef*value
    return {k:v for k,v in out.items() if v}

def main():
    primary=json.loads(PRIMARY.read_text());geometry=json.loads(GEOMETRIC.read_text())
    assert primary['passed'] and geometry['passed']
    gamma=np.frombuffer(fock.GAMMA.read_bytes(),dtype='<i2',count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    c=np.zeros((32,32),dtype=np.int64)
    for i in range(32):c[i,31-i]=sign(i)
    v4=form_source(gamma,c,(6,7,8,9),16)
    forward=np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])
    pbw=fock.load_pbw();inverse={s:i for i,s in enumerate(pbw[0])}
    rows=[];sources=[]
    for power,degree in ((5,12),(3,8),(1,4)):
        split=v4
        for divisor in range(1,power+1):split=wedge_l(split,divisor)
        unit=(block_transform(split,forward) if degree==12
              else exterior_transform(split,forward,2**(degree//2)))
        assert len(split)=={12:2002,8:364,4:14}[degree]
        assert len(unit)=={12:8008,8:1456,4:56}[degree]
        sources.append((sorted(unit.items()),8192//(2**(degree+1))))
    for inp,out in ((54817,26898),(5864,27070),(27031,5739)):
        row=[]
        for records,factor in sources:
            intermediate=source_action(records,inp)
            image,_=right_q.left_f_after_t(intermediate,pbw,inverse)
            row.append(factor*image.get(out,0))
        rows.append(row)
    assert rows==[[29736960,540672000,216268800],
                 [-193290240,-281149440,-64880640],
                 [-1932902400,-843448320,-43253760]]
    a,b,c=rows
    determinant=a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
    assert determinant==-20250963208577791033344000
    assert all(geometry['rows'][i]['lowest_h']==5 for i in (1,3,5))
    receipt={'schema':'p06-grade16-h5-geometric-independent-audit-v1','passed':True,
             'common_integer_source_scale':8192,'target_rows':rows,'determinant':determinant,
             'scope':'Independent geometric source assembly and direct PBW replay of the three q2/q4/q6 h5 target rows, using separate general exterior rotor on degrees8/4 and block rotor on degree12. N4+sN2+s²N0 ambient correction not tested.',
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (PRIMARY,GEOMETRIC,fock.PBW,fock.GAMMA)}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),determinant)

if __name__=='__main__':main()
