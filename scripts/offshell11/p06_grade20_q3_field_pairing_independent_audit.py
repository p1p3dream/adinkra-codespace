#!/usr/bin/env python3
"""Invariant field-side pairing and correct split-frame warning for q3 20100."""

import hashlib
import json
import struct
from collections import defaultdict,Counter
from fractions import Fraction
from pathlib import Path

from p06_grade20_q3_20100_abstract_clebsch import step,combine
from p06_psi_gamma_traceless_highest import source_step

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
RELATION=BASE/'actual-image-curvature-fourform-grade20-q3-relation-rank.json'
PATHS=BASE/'actual-image-curvature-fourform-grade20-q3-20100-pbw-path-basis.json'
LONG=BASE/'actual-image-curvature-fourform-grade20-q3-20100-longitudinal.json'
THETA=BASE/'actual-image-curvature-fourform-grade20-q3-20100-longitudinal.bin'
OUT=BASE/'actual-image-curvature-fourform-grade20-q3-20100-field-pairing-independent-audit.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def weyl(state):
    out=defaultdict(int)
    for (sym,wedge),value in state.items():
        target_sym=[10-i for i in sym]
        target_wedge=[10-i for i in wedge]
        sign=(-1)**sum(i==5 for i in sym+wedge)
        sign*=(-1)**sum(target_wedge[i]>target_wedge[j]
                        for i in range(4) for j in range(i+1,4))
        out[(tuple(sorted(target_sym)),tuple(sorted(target_wedge)))]+=sign*value
    return {k:v for k,v in out.items() if v}

def gram(i,j):
    if i==j==5:return Fraction(1)
    if i!=5 and j==10-i:return Fraction(1,2)
    return Fraction(0)

def determinant(a):
    m=[row[:] for row in a];n=len(m);out=Fraction(1)
    for col in range(n):
        pivot=next((i for i in range(col,n) if m[i][col]),None)
        if pivot is None:return Fraction(0)
        if pivot!=col:m[pivot],m[col]=m[col],m[pivot];out=-out
        z=m[col][col];out*=z
        for i in range(col+1,n):
            factor=m[i][col]/z
            for j in range(col,n):m[i][j]-=factor*m[col][j]
    return out

def raw_pair(field,raw_sym,raw_wedge):
    low=weyl(field)
    total=Fraction(0);hits=[]
    for (sym,wedge),value in low.items():
        if sym!=(5,5,5):continue
        form_det=determinant([[gram(i,j) for j in wedge] for i in raw_wedge])
        if form_det:
            total+=value*form_det;hits.append([list(sym),list(wedge),value,str(form_det)])
    return total,hits

def main():
    relation=json.loads(RELATION.read_text())
    seed={(tuple(sym),tuple(wedge)):int(2*Fraction(c))
          for (sym,wedge),v in zip(relation['20100_weight_columns'],relation['highest_vector'])
          if (c:=Fraction(v))}
    paths=[tuple(x) for x in json.loads(PATHS.read_text())['final_paths']]
    coeff=json.loads(LONG.read_text())['integer_path_coefficients']
    columns=[]
    for path in paths:
        s=seed
        for r in path:s=step(s,r,False)
        columns.append(s)
    highest=combine(columns,coeff)
    raw_high=((5,5,5),(0,1,2,5))
    pair_high,hits_high=raw_pair(highest,*raw_high)
    assert highest[raw_high]==72 and pair_high!=0
    lowered=highest
    for root in (2,1,0):lowered=step(lowered,root,False)
    raw_split=((5,5,5),(1,2,3,5))
    pair_split,hits_split=raw_pair(lowered,*raw_split)
    assert lowered[raw_split]==72 and pair_split!=0
    blob=THETA.read_bytes();assert blob[:8]==b'P06G3LD1'
    n=struct.unpack_from('<I',blob,8)[0]
    theta=dict(struct.unpack_from('<Iq',blob,12+12*i) for i in range(n))
    theta_lower=theta
    for root in (2,1,0):theta_lower=source_step(theta_lower,root,False)
    assert theta_lower
    z_occ=Counter((m&65535).bit_count() for m in theta)
    lowered_occ=Counter((m&65535).bit_count() for m in theta_lower)
    assert z_occ=={14:1118} and lowered_occ=={13:1118}
    result={'schema':'p06-grade20-q3-20100-field-pairing-independent-v1','passed':True,
            'highest_raw_field_coordinate':72,
            'highest_invariant_pairing_with_opposite':str(pair_high),
            'highest_pairing_hits':hits_high,
            'spin9_lowering_path':[2,1,0],
            'spin9_raw_field_coordinate':72,
            'spin9_invariant_pairing_with_opposite':str(pair_split),
            'spin9_pairing_hits':hits_split,
            'z_frame_theta_first_half_occupancy':dict(z_occ),
            'lowered_theta_first_half_occupancy':dict(lowered_occ),
            'boost_warning':'The archived z-frame occupancy is not the split-frame radical N for p(s)=v1+s w1. The Spin rotor must be inverted before assigning s-adic boost valuation. The apparent half-integral exponent from z-frame N2 is not a polynomiality obstruction.',
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (RELATION,PATHS,LONG,THETA)},
            'scope':'Exact nonzero invariant field-side pairing and occupancy correction. This establishes nonzero longitudinal physical projection, not the full split s-jet, selector, or off-shell closure.'}
    OUT.write_text(json.dumps(result,sort_keys=True,indent=2)+'\n')
    print(OUT,sha(OUT),pair_high,pair_split)

if __name__=='__main__':main()
