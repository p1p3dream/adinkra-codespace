#!/usr/bin/env python3
"""Independent logical intersection audit for grade24/26 regular-G4 C_sigma maps."""
import hashlib
import json
import struct
from collections import Counter
from itertools import combinations
from pathlib import Path

import p06_fourform_source_hom_exact_independent_audit as character
from p06_curvature_fourform_grade26_hom_independent import fixture

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
TARGET=P06/'actual-image-curvature-fourform-grade24-26-regular-constrained-closure.json'
G24=P06/'actual-image-curvature-fourform-grade24-full-hom-positive.json'
TRANS=P06/'actual-image-curvature-fourform-grade24-transverse-sources.json'
SOURCE=P06/'actual-image-curvature-fourform-grade24-q0-theta24.bin'
G26=P06/'actual-image-curvature-fourform-grade26-full-hom-no-go.json'
KOSZUL=P06/'actual-image-curvature-fourform-regular-koszul-rank-independent-audit.json'
OUT=P06/'actual-image-curvature-fourform-grade24-26-regular-constrained-independent-audit.json'

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    target=json.loads(TARGET.read_text());assert target['passed']
    g24=json.loads(G24.read_text());assert g24['passed']
    g26=json.loads(G26.read_text());assert g26['passed']
    trans=json.loads(TRANS.read_text());assert trans['passed']
    koszul=json.loads(KOSZUL.read_text());assert koszul['passed']
    blob=SOURCE.read_bytes();assert blob[:8]==b'P06PSGH1'
    count=struct.unpack_from('<I',blob,8)[0]
    assert count==364 and len(blob)==12+12*count
    records=[struct.unpack_from('<Iq',blob,12+12*i) for i in range(count)]
    assert all(value for _,value in records)
    assert sha(SOURCE)==trans['outputs']['q0-theta24']['sha256']
    assert trans['input'].endswith('i_p A=0')
    kernel=g24['unique_primitive_constrained_coefficients']
    assert kernel==[-3,-10,-2,26,0,154]
    assert g24['column_order'][0]=='q0 theta24 00010'
    assert kernel[0]!=0 and count>0
    # Nonzero Spin11-equivariant map from irreducible Lambda4 V is injective.
    # Thus q0 does not annihilate the transverse test in regular ker i_p.
    assert target['grade24']['C_plus_C_minus_kernel_dimension']==1
    assert target['grade24']['regular_descending_dimension']==3
    assert target['grade26']['C_plus_C_minus_kernel_dimension']==0
    assert target['grade26']['regular_descending_dimension']==2
    assert g26['C_plus_determinant']!=0 and g26['C_minus_determinant']!=0
    assert koszul['grade_controls']['24']=={'hom':6,'regular_descent':3}
    assert koszul['grade_controls']['26']=={'hom':4,'regular_descent':2}
    # Recount every B5 Hom column independently of either grade producer.
    form=Counter()
    for choice in combinations(range(11),4):
        weight=character.ZERO
        for i in choice:weight=character.add(weight,character.V[i])
        form[weight]+=1
    shifts=character.rho_shifts()
    hom={}
    for grade in (24,26):
        row=[]
        for q in range((32-grade)//2+1):
            source=character.tensor(character.symmetric(q),form)
            target=fixture(grade+2*q)
            count=0
            for label,copies in target.items():
                lam=character.highest(label)
                if lam is None:continue
                multiplicity=sum(sign*source.get(character.add(lam,delta),0)
                                 for delta,sign in shifts.items())
                assert multiplicity>=0
                count+=multiplicity*copies
            row.append(count)
        hom[str(grade)]=row
    assert hom=={'24':[1,1,3,1,0],'26':[1,1,2,0]}
    receipt={'schema':'p06-grade24-26-regular-constrained-independent-audit-v1',
             'passed':True,'grade24_unique_C_kernel':kernel,
             'grade24_q0_regular_relation_failure':'On transverse A with i_p A=0, q0 source is nonzero (364 records); irreducible Lambda4 injection and unique C line with q0=-3 give D4 intersect C_sigma=0.',
             'grade26_C_rank_witnesses':[g26['C_plus_determinant'],g26['C_minus_determinant']],
             'independent_full_Hom_dimensions_by_q':hom,
             'grade26_inference':'Full Hom C_sigma kernel zero, hence regular-descending subspace intersection zero.',
             'scope':'Strict homogeneous source-level regular-G4 constrained-map exclusions at grades24 and26; no image-only descent, selector, mixed-grade or off-shell claim.',
             'input_sha256':{str(path.relative_to(ROOT)):sha(path)
                              for path in (TARGET,G24,TRANS,SOURCE,G26,KOSZUL)}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(OUT,sha(OUT))
if __name__=='__main__':main()
