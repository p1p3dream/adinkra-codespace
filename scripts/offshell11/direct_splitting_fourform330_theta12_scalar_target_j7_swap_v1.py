#!/usr/bin/env python3
"""Exact theta10 grade-seven scalar target from the grade-three factor swap."""
import hashlib
import itertools
import json
import struct
import sys
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import p06_grade24_h3_type768_highest_gate as spin
from direct_splitting_fourform330_d1_320_theta6_highest import sign
from direct_splitting_fourform330_theta12_first_lift_compact_reconstruct_v1 import (
    MAGIC,read_compact,columns_at_weight)
from direct_splitting_fourform330_theta12_scalar_target_j5_reconstruct_v1 import (
    lie_residual_fast)
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as charge

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OLD=BASE/'theta12_scalar_target_theta10_j3_basis_v1.json'
CHAR=BASE/'theta12_character_preflight_v1.json'
PHASE=ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
OUT=BASE/'theta12_scalar_target_theta10_j7_swap_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def mul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])


def raising_residual(columns,vector):
    residual=defaultdict(int)
    for (radical,active),coefficient in zip(columns,vector):
        if not coefficient:continue
        for root in range(4):
            for factor,items in enumerate((radical,active)):
                for slot,old in enumerate(items):
                    moved=spin.spin_raise(old,root)
                    if moved is None:continue
                    changed=items[:slot]+(moved,)+items[slot+1:]
                    orientation=sign(changed)
                    if not orientation:continue
                    key=(root,tuple(sorted(changed)),active) if factor==0 else (
                        root,radical,tuple(sorted(changed)))
                    residual[key]+=orientation*coefficient
    return sum(bool(value) for value in residual.values())


def main():
    old=json.loads(OLD.read_text())
    char=json.loads(CHAR.read_text())
    assert old['passed'] and old['invariant_dimension']==2
    assert char['passed'] and char['radical_graded_counts']['theta10_scalar_target'][7]['singlets']==2
    old_binary=ROOT/old['basis_binary']
    assert old['basis_binary_sha256']==sha(old_binary)
    source=read_compact(old_binary)
    assert (source['degree'],source['k'],source['width'],source['nullity'])==(10,3,47680,2)
    old_columns=columns_at_weight(10,3,(0,0,0,0))
    new_columns=columns_at_weight(10,7,(0,0,0,0))
    assert len(old_columns)==len(new_columns)==47680
    old_index={key:i for i,key in enumerate(old_columns)}
    transfer=[old_index[active,radical] for radical,active in new_columns]
    assert len(set(transfer))==47680
    basis=[[old_vector[index] for index in transfer] for old_vector in source['vectors']]
    residual=[raising_residual(new_columns,vector) for vector in basis]
    assert residual==[0,0]
    print('exact raising passed',flush=True)
    phase=json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    g,c,h=scalar.frame();maps=image.spinor_maps(g,c,phase,charge.charge_dual())
    physical=[]
    for vector in basis:
        out=defaultdict(complex)
        for (radical,active),coefficient in zip(new_columns,vector):
            if not coefficient:continue
            parts=[maps[0][i] for i in radical]+[maps[1][i] for i in active]
            labels=[i for i,_ in parts]
            orientation=sign(labels);assert orientation
            value=complex(coefficient*orientation)
            for _,factor in parts:value*=complex(*factor)
            mask=sum(1<<i for i in labels)
            assert mask.bit_count()==10 and (mask&65535).bit_count()==7
            out[mask]+=value
        physical.append({mask:value for mask,value in out.items() if value})
    lie={f'{i},{j}':[lie_residual_fast(v,h,i,j) for v in physical]
         for i,j in itertools.combinations(range(9),2)}
    assert all(not any(values) for values in lie.values())
    print('all 36 physical rotations passed',flush=True)
    masks=[];coordinates=[]
    for mask in sorted(set(physical[0])|set(physical[1])):
        row=[image.gaussian(v.get(mask,0)) for v in physical]
        if not masks:
            masks.append(mask);coordinates.append(row)
        elif any(mul(coordinates[0][0],row[1])[axis]!=
                 mul(coordinates[0][1],row[0])[axis] for axis in (0,1)):
            masks.append(mask);coordinates.append(row);break
    assert len(masks)==2
    left=mul(coordinates[0][0],coordinates[1][1])
    right=mul(coordinates[0][1],coordinates[1][0])
    determinant=(left[0]-right[0],left[1]-right[1])
    assert any(determinant)
    binary=OUT.with_suffix('.bin')
    maximum=max(abs(value) for vector in basis for value in vector)
    assert maximum<(1<<31)
    with binary.open('wb') as handle:
        handle.write(struct.pack('<8sIIIII',MAGIC,1,10,7,47680,2))
        for vector in basis:handle.write(struct.pack('<47680i',*vector))
    assert read_compact(binary)['vectors']==[tuple(vector) for vector in basis]
    report={'schema':'direct-splitting-fourform330-theta12-scalar-target-theta10-j7-swap-v1',
            'passed':True,'target_theta_degree':10,'radical_degree':7,
            'invariant_dimension':2,'weight_columns':47680,
            'factor_swap_is_permutation':True,'exact_raising_residual':residual,
            'all36_lie_residuals':lie,
            'abstract_basis_support':[sum(bool(x) for x in vector) for vector in basis],
            'physical_basis_support':[len(v) for v in physical],
            'coordinate_masks':masks,'coordinate_matrix':coordinates,
            'coordinate_determinant':determinant,
            'basis_binary':str(binary.relative_to(ROOT)),'basis_binary_sha256':sha(binary),
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (OLD,old_binary,CHAR,PHASE,Path(__file__))},
            'boundary':'Complete exact two-dimensional j7 scalar target by swapping the j3 exterior factors and checking every raising equation and physical rotation. Source response and first lift remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'supports':report['physical_basis_support'],
                      'masks':masks,'determinant':determinant}))


if __name__=='__main__':main()
