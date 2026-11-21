#!/usr/bin/env python3
"""Exact D5-highest longitudinal120 source from theta26 20100 PBW paths."""

import hashlib
import json
import math
import struct
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from p06_psi_gamma_traceless_highest import WEIGHTS,source_step
from p06_grade20_q3_20100_120_probe import add

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
SEED=BASE/'actual-image-curvature-fourform-grade20-q3-20100-theta26-highest.bin'
PATHS=BASE/'actual-image-curvature-fourform-grade20-q3-20100-pbw-path-basis.json'
OUT=BASE/'actual-image-curvature-fourform-grade20-q3-20100-longitudinal.bin'
RECEIPT=BASE/'actual-image-curvature-fourform-grade20-q3-20100-longitudinal.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def fifth(state):
    e4=lambda x:source_step(x,3,True)
    e5=lambda x:source_step(x,4,True)
    return add(add(e5(e5(e4(state))),e5(e4(e5(state))),-2),e4(e5(e5(state))))

def rank_kernel(rows,width):
    matrix=[[Fraction(x) for x in row] for row in rows]
    pivots=[]
    for col in range(width):
        pivot=next((r for r in range(len(pivots),len(matrix)) if matrix[r][col]),None)
        if pivot is None:continue
        r=len(pivots);matrix[r],matrix[pivot]=matrix[pivot],matrix[r]
        z=matrix[r][col];matrix[r]=[x/z for x in matrix[r]]
        for s in range(len(matrix)):
            if s!=r and matrix[s][col]:
                z=matrix[s][col];matrix[s]=[x-z*y for x,y in zip(matrix[s],matrix[r])]
        pivots.append(col)
    basis=[]
    for free in range(width):
        if free in pivots:continue
        vec=[Fraction(0)]*width;vec[free]=1
        for r,p in enumerate(pivots):vec[p]=-matrix[r][free]
        basis.append(vec)
    return len(pivots),basis

def main():
    blob=SEED.read_bytes();assert blob[:8]==b'P06G3HW1'
    count=struct.unpack_from('<I',blob,8)[0]
    seed=dict(struct.unpack_from('<Iq',blob,12+12*i) for i in range(count))
    paths=[tuple(x) for x in json.loads(PATHS.read_text())['final_paths']]
    assert len(paths)==21
    columns=[]
    for path in paths:
        state=seed
        for root in path:state=source_step(state,root,False)
        assert state
        columns.append(state)
    image=[]
    for root in range(4):image.append([source_step(col,root,True) for col in columns])
    image.append([fifth(col) for col in columns])
    rows=[]
    for block in image:
        for mask in sorted(set().union(*(set(v) for v in block))):
            rows.append([v.get(mask,0) for v in block])
    rank,basis=rank_kernel(rows,len(columns))
    assert rank==20 and len(basis)==1
    den=math.lcm(*(x.denominator for x in basis[0]))
    coeff=[int(x*den) for x in basis[0]]
    g=math.gcd(*coeff);coeff=[x//g for x in coeff]
    state=defaultdict(int)
    for col,c in zip(columns,coeff):
        for mask,v in col.items():state[mask]+=c*v
    state={mask:v for mask,v in state.items() if v}
    assert state and all(not source_step(state,root,True) for root in range(4)) and not fifth(state)
    assert all(mask.bit_count()==26 and tuple(sum(WEIGHTS[i][a] for i in range(32) if mask>>i&1)
                        for a in range(5))==(2,2,2,0,0) for mask in state)
    g=math.gcd(*state.values());state={mask:v//g for mask,v in state.items()}
    payload=bytearray(b'P06G3LD1'+struct.pack('<I',len(state)))
    for mask,value in sorted(state.items()):payload.extend(struct.pack('<Iq',mask,value))
    OUT.write_bytes(payload)
    receipt={'schema':'p06-grade20-q3-20100-longitudinal-v1','passed':True,
             'path_count':len(paths),'raising_matrix_rows':len(rows),
             'raising_matrix_rank':rank,'d5_highest_nullity':len(basis),
             'integer_path_coefficients':coeff,'source_gcd':g,
             'source_support':len(state),'source_max_abs':max(map(abs,state.values())),
             'first_cell':list(min(state.items())),'five_d5_raising_checks':True,
             'payload_path':str(OUT.relative_to(ROOT)),'payload_sha256':sha(OUT),
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (SEED,PATHS)},
             'scope':'Unique D5 120 highest theta26 20100 source line from PBW lowering. Abstract field Clebsch and C_sigma/Fhat still require separate checks.'}
    RECEIPT.write_text(json.dumps(receipt,sort_keys=True,indent=2)+'\n')
    print(RECEIPT,sha(RECEIPT),len(state),coeff)

if __name__=='__main__':main()
