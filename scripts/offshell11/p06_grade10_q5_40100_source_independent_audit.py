#!/usr/bin/env python3
"""Independent theta10 highest, L5, field and D5 source replay for q5 40100."""
from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from pathlib import Path
import hashlib
import math
import struct
import json
import sys

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'scripts'))
P06=ROOT/'docs/11d-offshell-work/P06'
OUT=P06/'actual-image-curvature-fourform-grade10-q5-theta20-40100-source-independent-audit.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p,magic):
    raw=p.read_bytes();assert raw[:8]==magic
    n,=struct.unpack_from('<I',raw,8);assert len(raw)==12+12*n
    return dict(struct.unpack_from('<Iq',raw,12+12*i) for i in range(n))

def null_vector(rows,width):
    a=[[Fraction(row.get(i,0)) for i in range(width)] for row in rows]
    pivots=[]
    for col in range(width):
        r=next((j for j in range(len(pivots),len(a)) if a[j][col]),None)
        if r is None:continue
        p=len(pivots);a[p],a[r]=a[r],a[p]
        scale=a[p][col];a[p]=[x/scale for x in a[p]]
        for j in range(len(a)):
            if j==p or not a[j][col]:continue
            scale=a[j][col]
            a[j]=[x-scale*y for x,y in zip(a[j],a[p])]
        pivots.append(col)
    assert len(pivots)==width-1
    free=next(i for i in range(width) if i not in pivots)
    v=[Fraction(0)]*width;v[free]=1
    for row,col in enumerate(pivots):v[col]=-a[row][free]
    den=math.lcm(*(x.denominator for x in v))
    ints=[int(x*den) for x in v]
    gcd=math.gcd(*ints);ints=[x//gcd for x in ints]
    if next(x for x in ints if x)<0:ints=[-x for x in ints]
    return len(pivots),ints

def main():
    from generate_level18_direct_kernels import half_groups,highest,weight_basis
    from p06_grade18_hook_highest_seeds import coefficient
    from p06_grade18_q4_20010_longitudinal_export import field_step,field_pair
    from p06_psi_gamma_traceless_highest import source_step
    from p06_grade10_q5_30010_source_independent_audit import descend
    field_path=P06/'actual-image-curvature-fourform-grade12-q5-theta22-40100-aux-field-seed.json'
    primary_path=P06/'actual-image-curvature-fourform-grade10-q5-theta20-40100-longitudinal.json'
    prior_path=P06/'actual-image-curvature-fourform-grade12-q5-theta22-40100-independent-audit.json'
    field,primary,prior=[json.loads(p.read_text()) for p in (field_path,primary_path,prior_path)]
    assert prior['passed'] and prior['field_pairing']=='1008'
    paths=[tuple(p) for p in field['field_D5_paths']]
    coeffs=field['field_D5_path_coefficients']
    assert len(paths)==len(coeffs)==114
    abstract={((0,0,0,0),(0,1,2)):1}
    field_image=descend(abstract,paths,coeffs,field_step)
    physical=((5,5,5,5),(0,1,2))
    pairing,_=field_pair(field_image,physical)
    assert field_image[physical]==8064 and str(pairing)=='1008'
    basis10=weight_basis(10,highest('40100'),half_groups(0),half_groups(16))
    assert len(basis10)==70
    matrix={}
    for col,mask in enumerate(basis10):
        for root in range(5):
            for target,value in source_step({mask:1},root,True).items():
                matrix.setdefault((root,target),{})[col]=value
    rank,vector=null_vector(list(matrix.values()),70)
    assert rank==69
    theta10={m:v for m,v in zip(basis10,vector) if v}
    assert all(not source_step(theta10,r,True) for r in range(5))
    basis20=weight_basis(20,highest('40100'),half_groups(0),half_groups(16))
    seed={m:v for m in basis20 if (v:=coefficient(m,theta10,5))}
    divisor=math.gcd(*seed.values());seed={m:v//divisor for m,v in seed.items()}
    assert len(seed)==372 and all(not source_step(seed,r,True) for r in range(5))
    image=descend(seed,paths,coeffs,source_step)
    source_divisor=math.gcd(*image.values())
    image={m:v//source_divisor for m,v in image.items()}
    positive_path=ROOT/primary['positive_D5']
    saved=read(positive_path,b'P06G10L1')
    if image!=saved:
        assert {m:-v for m,v in image.items()}==saved
        image=saved
    assert len(image)==166088 and source_divisor==192
    receipt={'schema':'p06-grade10-q5-40100-source-independent-audit-v1','passed':True,
             'theta10_weight_columns':len(basis10),'theta10_raising_rows':len(matrix),
             'theta10_raising_rank':rank,'theta10_highest_support':len(theta10),
             'theta20_L5_support':len(seed),'theta20_L5_divisor':divisor,
             'field_physical_coordinate':field_image[physical],
             'field_opposite_pairing':str(pairing),
             'D5_paths':len(paths),'positive_D5_support':len(image),
             'positive_D5_divisor':source_divisor,'all_positive_masks_equal':True,
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in
                (field_path,primary_path,prior_path,positive_path)},
             'scope':'Independent exact 70-column theta10 highest kernel, L5 theta20 seed, 114-path D5 positive source and E3 field opposite pairing. Cyclic/formal/h2 jets are independently audited separately. No C_sigma/Fhat/selector conclusion.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),len(image))

if __name__=='__main__':main()
