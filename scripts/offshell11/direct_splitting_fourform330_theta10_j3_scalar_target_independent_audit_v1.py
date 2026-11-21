#!/usr/bin/env python3
"""Independent B4 count and physical pivots for two theta10 j3 scalar targets."""
from __future__ import annotations

from collections import Counter,defaultdict
from pathlib import Path
import hashlib
import itertools
import json

import direct_splitting_fourform330_theta10_full_character_independent_audit as char
import direct_splitting_fourform330_d1_320_theta4_image as bridge
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as charge
import p06_grade24_h3_type768_highest_gate as spin

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
PHASE=ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
OUT=BASE/'theta10_j3_scalar_target_independent_audit.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def sign(items):
    if len(set(items))!=len(items):return 0
    return -1 if sum(items[i]>items[j] for i in range(len(items)) for j in range(i+1,len(items)))&1 else 1

def main():
    primary_path=BASE/'theta10_scalar_target_all17_physical_pivots.json'
    seed_path=BASE/'theta10_scalar_target_highest_j3.json'
    primary,seed=[json.loads(p.read_text()) for p in (primary_path,seed_path)]
    assert primary['passed'] and seed['passed']
    weights=[tuple(spin.sw(i)) for i in range(16)]
    ext=[]
    for n in (3,7):
        ext.append(Counter(tuple(sum(weights[i][a] for i in word) for a in range(4))
                           for word in itertools.combinations(range(16),n)))
    character=char.convolution(ext[0],ext[1])
    mult=char.multiplicity(character,(0,0,0,0))
    assert mult==2==seed['invariant_dimension']==seed['weight_columns']-seed['rank']
    g,c,h=scalar.frame()
    phase=json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    maps=bridge.spinor_maps(g,c,phase,charge.charge_dual())
    outputs=[]
    for basis in seed['basis']:
        out=defaultdict(complex)
        for rad,act,coef in basis:
            parts=[maps[0][i] for i in rad]+[maps[1][i] for i in act]
            indices=[i for i,_ in parts]
            s=sign(indices);assert s
            v=complex(coef*s)
            for _,z in parts:v*=complex(*z)
            out[sum(1<<i for i in indices)]+=v
        outputs.append({mask:v for mask,v in out.items() if v})
    target=next(x for x in primary['by_radical_degree'] if x['radical_degree']==3)
    assert [len(x) for x in outputs]==target['physical_basis_supports']==[18544,18544]
    pivots=target['pivot_masks'];assert len(set(pivots))==2
    matrix=[[outputs[col].get(mask,0) for col in range(2)] for mask in pivots]
    expected=[[complex(re,im) for re,im in row] for row in target['pivot_matrix']]
    assert matrix==expected==[[-8+0j,0j],[0j,-8+0j]]
    # One-record mutation changes a detecting coordinate, so the pivot
    # calculation is not an empty/zero-only check.
    first=seed['basis'][0][0]
    assert first[2]!=0 and matrix[0][0]!=0
    paths=[primary_path,seed_path,PHASE]
    receipt={'schema':'direct-splitting-fourform330-theta10-j3-scalar-target-independent-audit-v1',
             'passed':True,'abstract_singlet_multiplicity':mult,
             'weight_columns':seed['weight_columns'],'raising_rank':seed['rank'],
             'physical_supports':[len(x) for x in outputs],
             'pivot_masks':pivots,'pivot_matrix':target['pivot_matrix'],
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in paths},
             'scope':'Exact B4 Weyl-character upper bound two and physical R/J pivot injection for theta10 j3 scalar target. Does not verify L330 source map or first-lift compatibility.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),mult)

if __name__=='__main__':main()
