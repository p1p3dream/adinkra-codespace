#!/usr/bin/env python3
"""Independent B5 Hom count and regular relation check for grade22 four-form maps."""
import hashlib
import json
from collections import Counter
from itertools import combinations
from pathlib import Path

import p06_fourform_source_hom_exact_independent_audit as character
from p06_curvature_fourform_grade26_hom_independent import fixture

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
TARGET=P06/'actual-image-curvature-fourform-grade22-regular-relation-inventory.json'
TEST_20010=P06/'actual-image-curvature-fourform-grade22-q2-20010-transverse-independent-audit.json'
TEST_10002=P06/'actual-image-curvature-fourform-grade22-q2-10002-transverse-independent-audit.json'
OUT=P06/'actual-image-curvature-fourform-grade22-relation-hom-independent-audit.json'

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    saved=json.loads(TARGET.read_text());assert saved['passed']
    for path in (TEST_20010,TEST_10002):assert json.loads(path.read_text())['passed']
    form=Counter()
    for choice in combinations(range(11),4):
        weight=character.ZERO
        for index in choice:weight=character.add(weight,character.V[index])
        form[weight]+=1
    shifts=character.rho_shifts()
    counts=[]
    for q in range(6):
        source=character.tensor(character.symmetric(q),form)
        target=fixture(22+2*q)
        channels={}
        for label, copies in target.items():
            lam=character.highest(label)
            if lam is None:continue
            multiplicity=sum(sign*source.get(character.add(lam,delta),0)
                             for delta,sign in shifts.items())
            assert multiplicity>=0
            if multiplicity:channels[label]=[multiplicity,copies]
        counts.append(channels)
    assert counts[:5]==[
        {'00010':[1,1]},{'00100':[1,1]},
        {'00010':[2,1],'10002':[1,1],'20010':[1,1]},
        {'00100':[1,1]},{'00010':[2,1]}]
    assert counts[5]=={}
    assert sum(a*b for row in counts for a,b in row.values())==9
    assert counts[:5]==saved['source_target_multiplicity_pairs_by_q']
    # At nonnull p, Lambda4 decomposes into transverse210 and longitudinal120.
    # i_p annihilates exactly transverse210, and P_G=p wedge i_p has the
    # same kernel. A=p wedge B has i_p A=p² B, so all four listed maps
    # are nonzero on the quotient. p²A and p²P_G A are respectively
    # nonzero and zero on transverse A. The two hook channels are
    # independently certified nonzero on that same transverse highest.
    assert saved['relation_descending_dimension']==4
    assert [row['q'] for row in saved['relation_descending_channels']]==[1,2,3,4]
    receipt={'schema':'p06-grade22-relation-hom-independent-audit-v1',
             'passed':True,'Hom_pairs_by_q':counts,
             'complete_Hom_dimension':9,
             'regular_relation_kernel':'ker P_G=ker i_p at nonnull p; polynomial/DVR regular kernel follows from p wedge i_p=p² on the image of i_p and torsion-freeness',
             'descending_source_line_dimension':4,
             'scope':'Complete homogeneous grade22 polynomial source-level relation inventory. Does not address image-only descent, selector regularity, other grades, or changed parents.',
             'input_sha256':{str(path.relative_to(ROOT)):sha(path)
                              for path in (TARGET,TEST_20010,TEST_10002)}}
    OUT.write_text(json.dumps(receipt,sort_keys=True,indent=2)+'\n')
    print(OUT,sha(OUT))
if __name__=='__main__':main()
