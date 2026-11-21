#!/usr/bin/env python3
"""Exact theta10 grade-eight and grade-nine scalar targets by factor swap."""
import argparse
import hashlib
import itertools
import json
import struct
import sys
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_d1_320_theta6_highest import sign
from direct_splitting_fourform330_theta12_first_lift_compact_reconstruct_v1 import (
    MAGIC,read_compact,columns_at_weight)
from direct_splitting_fourform330_theta12_scalar_target_j6_swap_v1 import raising_residual
from direct_splitting_fourform330_theta12_scalar_target_j5_reconstruct_v1 import lie_residual_fast
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as charge

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
CHAR=BASE/'theta12_character_preflight_v1.json'
PHASE=ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('j',type=int,choices=(8,9))
    args=parser.parse_args();j=args.j;old_k=10-j
    old_path=BASE/f'theta12_scalar_target_theta10_j{old_k}_basis_v1.json'
    old=json.loads(old_path.read_text())
    char=json.loads(CHAR.read_text())
    assert old['passed'] and old['invariant_dimension']==1
    assert char['radical_graded_counts']['theta10_scalar_target'][j]['singlets']==1
    columns=columns_at_weight(10,j,(0,0,0,0))
    assert len(columns)==old['weight_columns']
    lookup={key:i for i,key in enumerate(columns)}
    vector=[0]*len(columns)
    for radical,active,coefficient in old['abstract_basis']:
        col=lookup[tuple(active),tuple(radical)]
        assert not vector[col]
        vector[col]=coefficient
    assert sum(bool(x) for x in vector)==old['abstract_basis_support']
    residual=raising_residual(columns,vector)
    assert residual==0
    phase=json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    g,c,h=scalar.frame();maps=image.spinor_maps(g,c,phase,charge.charge_dual())
    physical=defaultdict(complex)
    for (radical,active),coefficient in zip(columns,vector):
        if not coefficient:continue
        parts=[maps[0][i] for i in radical]+[maps[1][i] for i in active]
        labels=[i for i,_ in parts]
        orientation=sign(labels);assert orientation
        value=complex(coefficient*orientation)
        for _,factor in parts:value*=complex(*factor)
        mask=sum(1<<i for i in labels)
        assert mask.bit_count()==10 and (mask&65535).bit_count()==j
        physical[mask]+=value
    physical={mask:value for mask,value in physical.items() if value}
    lie={f'{i},{k}':lie_residual_fast(physical,h,i,k)
         for i,k in itertools.combinations(range(9),2)}
    assert all(value==0 for value in lie.values())
    mask=min(physical)
    coordinate=list(image.gaussian(physical[mask]))
    assert any(coordinate)
    out=BASE/f'theta12_scalar_target_theta10_j{j}_swap_v1.json'
    binary=out.with_suffix('.bin')
    maximum=max(abs(x) for x in vector)
    assert maximum<(1<<31)
    with binary.open('wb') as handle:
        handle.write(struct.pack('<8sIIIII',MAGIC,1,10,j,len(columns),1))
        handle.write(struct.pack(f'<{len(columns)}i',*vector))
    assert read_compact(binary)['vectors']==[tuple(vector)]
    report={'schema':'direct-splitting-fourform330-theta12-scalar-target-high-swap-v1',
            'passed':True,'target_theta_degree':10,'radical_degree':j,
            'invariant_dimension':1,'weight_columns':len(columns),
            'factor_swap_is_permutation':True,'exact_raising_residual':residual,
            'all36_lie_residuals':lie,
            'abstract_basis_support':sum(bool(x) for x in vector),
            'physical_basis_support':len(physical),
            'coordinate_mask':mask,'coordinate_value':coordinate,
            'basis_binary':str(binary.relative_to(ROOT)),
            'basis_binary_sha256':sha(binary),
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (old_path,CHAR,PHASE,Path(__file__))},
            'boundary':'Complete one-dimensional scalar target by exterior-factor swap and exact raising/physical checks. Source response and first lift remain open.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),
                      'sha256':sha(out),'j':j,
                      'coordinate_mask':mask,'coordinate_value':coordinate}))


if __name__=='__main__':main()
