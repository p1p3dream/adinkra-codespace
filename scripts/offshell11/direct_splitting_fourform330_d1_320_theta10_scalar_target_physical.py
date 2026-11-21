#!/usr/bin/env python3
"""Injective physical coordinate pivots for all 17 scalar target singlets."""
import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
from direct_splitting_fourform330_d1_320_theta6_highest import sign

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
PHASE=ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
OUT=BASE/'theta10_scalar_target_all17_physical_pivots.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    phase=json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    g,c,h=scalar.frame()
    maps=image.spinor_maps(g,c,phase,cd.charge_dual())
    all_rows=[];bindings={str(PHASE.relative_to(ROOT)):sha(PHASE)}
    for j in range(9):
        path=BASE/f'theta10_scalar_target_highest_j{j}.json'
        data=json.loads(path.read_text());assert data['passed']
        bindings[str(path.relative_to(ROOT))]=sha(path)
        physical=[]
        for seed in data['basis']:
            output=defaultdict(lambda:(0,0))
            for radical,active,coefficient in seed:
                parts=[maps[0][i] for i in radical]+[maps[1][i] for i in active]
                labels=[i for i,_ in parts]
                orientation=sign(labels);assert orientation
                value=complex(coefficient*orientation)
                for _,factor in parts:value*=complex(*factor)
                mask=sum(1<<i for i in labels)
                assert mask.bit_count()==8 and (mask&65535).bit_count()==j
                re,im=image.gaussian(value)
                old=output[mask]
                output[mask]=(old[0]+re,old[1]+im)
            physical.append({mask:value for mask,value in output.items() if any(value)})
        owners=defaultdict(list)
        for copy,rows in enumerate(physical):
            for mask,value in rows.items():owners[mask].append((copy,value))
        pivots=[];diagonal=[]
        for copy in range(len(physical)):
            candidates=[(abs(v[0])+abs(v[1]),mask,v)
                        for mask,items in owners.items() if len(items)==1
                        for index,v in items if index==copy]
            assert candidates,(j,copy)
            _,mask,value=min(candidates)
            pivots.append(mask);diagonal.append(value)
        assert len(set(pivots))==len(pivots) and all(any(v) for v in diagonal)
        all_rows.append({'radical_degree':j,'invariant_dimension':len(physical),
                         'physical_basis_supports':[len(x) for x in physical],
                         'pivot_masks':pivots,'pivot_values':diagonal,
                         'pivot_matrix':[[list(rows.get(mask,(0,0))) for rows in physical]
                                         for mask in pivots]})
    assert sum(row['invariant_dimension'] for row in all_rows)==17
    report={'schema':'direct-splitting-fourform330-theta10-scalar-target-all17-pivots-v1',
            'passed':True,'target_theta_degree':8,'invariant_dimension':17,
            'by_radical_degree':all_rows,'bindings':bindings,
            'proof':'Each per-grade physical coordinate matrix is diagonal with nonzero entries, hence injective on the complete abstract singlet basis.',
            'boundary':'Physical scalar target injection only. L330 source map and first-lift compatibility remain separate.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'dimensions':[x['invariant_dimension'] for x in all_rows]}))


if __name__=='__main__':main()
