#!/usr/bin/env python3
"""Three correction-free h5 rows reduce grade16 geometry to two lines."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from math import gcd,lcm
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
H3=P06/'actual-image-curvature-fourform-grade16-h3-complete-ambient-three-row-rank.json'
TARGET=P06/'actual-image-curvature-fourform-grade16-h5-geometric-independent-audit.json'
N4=[P06/f'actual-image-curvature-fourform-grade16-h5-n4-indexed-row{i}.json' for i in (1,2,3)]
N2=P06/'actual-image-curvature-fourform-grade16-h5-27031-n2-independent-audit.json'
N2_OLD=P06/'actual-image-selector-n2-weight-rows-independent-audit.json'
N0=P06/'actual-image-curvature-fourform-grade16-h5-n0-correction-rows.json'
W4=P06/'actual-image-selector-n4-radial-wedge-independent-audit.json'
FULL=P06/'actual-image-curvature-fourform-grade16-full13-stream-rank.json'
OUT=P06/'actual-image-curvature-fourform-grade16-h5-complete-ambient-three-row-rank.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def kernel(matrix):
    a=[[Fraction(x) for x in row] for row in matrix]
    pivots=[];r=0
    for col in range(len(a[0])):
        choice=next((i for i in range(r,len(a)) if a[i][col]),None)
        if choice is None:continue
        a[r],a[choice]=a[choice],a[r]
        step=a[r][col];a[r]=[x/step for x in a[r]]
        for i in range(len(a)):
            if i!=r:
                step=a[i][col];a[i]=[x-step*y for x,y in zip(a[i],a[r])]
        pivots.append(col);r+=1
        if r==len(a):break
    vectors=[]
    for free in (j for j in range(len(a[0])) if j not in pivots):
        v=[Fraction(0)]*len(a[0]);v[free]=1
        for i,col in enumerate(pivots):v[col]=-a[i][free]
        denominator=lcm(*(x.denominator for x in v))
        w=[int(x*denominator) for x in v]
        divisor=gcd(*w)
        vectors.append([x//divisor for x in w])
    return pivots,vectors

def main():
    inputs=(H3,TARGET,*N4,N2,N2_OLD,N0,W4,FULL)
    docs=[json.loads(p.read_text()) for p in inputs]
    assert all(d['passed'] for d in docs)
    h3,target,*rest=docs
    for expected,receipt in zip(((54817,26898),(5864,27070),(27031,5739)),docs[2:5]):
        assert receipt['full_raw_target_weight_basis_zero']
        entries=[e for e in receipt['entries'] if 'sector' in e]
        assert len(entries)==4
        assert sum(e['target_weight_columns_scanned_until_first_hit'] for e in entries)==78436
        assert all(e['first_nonzero_raw_weight_basis'] is None for e in entries)
        assert (entries[0]['unit_input'],entries[0]['unit_output'])==expected
        assert receipt['entries'][-1]['unrestricted_physical_tensor_positive_control']['exact_row']!=['0','0']
    assert all(e['all_rows_zero'] for e in docs[5]['entries'])
    assert all(e['all_rows_zero'] for e in docs[6]['entries'])
    assert all(sector['Fhat_row']==['0','0'] for row in docs[7]['rows'] for sector in row['sectors'])
    assert docs[8]['passed']
    full=docs[9]
    raw=target['target_rows']
    assert raw==[[29736960,540672000,216268800],
                 [-193290240,-281149440,-64880640],
                 [-1932902400,-843448320,-43253760]]
    result_by_branch={}
    for branch in ('plus','minus'):
        basis=full['branch_results'][branch]['integer_kernel_basis']
        assert len(basis)==10
        matrix=[[sum(raw[row][j]*v[col] for j,col in enumerate((1,3,5))) for v in basis[:5]]
                for row in range(3)]
        a,b,c=[r[:3] for r in matrix]
        determinant=a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
        assert determinant!=0
        pivots,vectors=kernel(matrix)
        assert pivots==[0,1,2] and len(vectors)==2
        assert all(all(sum(row[j]*v[j] for j in range(5))==0 for row in matrix) for v in vectors)
        result_by_branch[branch]={'matrix':matrix,'minor_K0_K1_K2':determinant,
                                  'rank':3,'kernel_basis_in_K0_to_K4':vectors}
    assert result_by_branch['plus']['minor_K0_K1_K2']==109912892075596051944302293549056000
    assert result_by_branch['minus']['minor_K0_K1_K2']==109912892075596051944302293549056000
    result={'schema':'p06-grade16-h5-complete-ambient-three-row-rank-v1','passed':True,
            'valid_full_grade16_selector_inference':False,
            'scope':'After independently sealed h1/h3 hook elimination, three h5 geometric target rows have rank3 on K0..K4. Complete ambient h4=N4+s*N2+s²*N0 type768 correction images vanish on the same rows. Thus at most two geometric source directions remain after necessary h5 tests. Their full h7 selector and nonzero physical-null image remain open.',
            'common_integer_source_scale':8192,
            'branch_results':result_by_branch,
            'ambient_N4_raw_weight_columns_per_row':78436,
            'W4_clifford_antisymmetry_control':'all 1820 quadruples times 256 states, direct24-permutation equals recursive W3 identity',
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in inputs}}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),result_by_branch)

if __name__=='__main__':main()
