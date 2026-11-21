#!/usr/bin/env python3
"""Exact radical-zero invariant coordinate in the theta-eight scalar target."""
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import p06_grade24_h3_type768_highest_gate as spin
from p06_selector_n1_128_right128_total768_highest import exact_kernel,add
from direct_splitting_fourform330_d1_320_theta6_highest import sign
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
import direct_splitting_fourform330_d1_320_theta4_scalar_target_basis as target4

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta10_leading_scalar_target_j0.json'
PHASE=ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
CHAR=BASE/'theta10_leading_scalar_target_character.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    char=json.loads(CHAR.read_text())
    if char['by_radical_degree'][0]['scalar_multiplicity']!=1:
        raise AssertionError('target character')
    columns=[items for items in itertools.combinations(range(16),8)
             if all(sum(spin.sw(i)[a] for i in items)==0 for a in range(4))]
    rows=defaultdict(dict)
    for col,items in enumerate(columns):
        for root in range(4):
            for slot,old in enumerate(items):
                moved=spin.spin_raise(old,root)
                if moved is None:continue
                changed=items[:slot]+(moved,)+items[slot+1:]
                orientation=sign(changed)
                if orientation:add(rows,(root,tuple(sorted(changed))),col,orientation)
    rank,basis=exact_kernel(rows,len(columns))
    if len(basis)!=1:raise AssertionError('target singleton')
    if any(sum(value*basis[0][col] for col,value in row.items())
           for row in rows.values()):raise AssertionError('raising residual')
    phase=json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    g,c,h=scalar.frame()
    maps=image.spinor_maps(g,c,phase,cd.charge_dual())
    physical=defaultdict(complex)
    for items,coefficient in zip(columns,basis[0]):
        if not coefficient:continue
        mapped=[maps[1][i] for i in items]
        labels=[i for i,_ in mapped]
        orientation=sign(labels)
        if not orientation:raise AssertionError('spinor collision')
        value=complex(coefficient*orientation)
        for _,factor in mapped:value*=complex(*factor)
        physical[sum(1<<i for i in labels)]+=value
    physical={mask:value for mask,value in physical.items() if value}
    if any(mask.bit_count()!=8 or mask&65535 for mask in physical):
        raise AssertionError('physical target radical zero')
    all36={f'{i},{j}':target4.lie_residual(physical,h,i,j)
           for i,j in itertools.combinations(range(9),2)}
    if any(all36.values()):raise AssertionError('physical Lie')
    pivot=min(physical)
    out={'schema':'direct-splitting-fourform330-theta10-leading-scalar-target-j0-v1',
         'passed':True,'target_theta_degree':8,'radical_degree':0,
         'weight_zero_columns':len(columns),'raising_rows':len(rows),
         'raising_rank':rank,'invariant_dimension':1,
         'basis_support':len(physical),
         'physical_basis':[[mask,*image.gaussian(value)]
                           for mask,value in sorted(physical.items())],
         'all36_physical_lie_residuals':all36,
         'coordinate_mask':pivot,
         'coordinate_value':list(image.gaussian(physical[pivot])),
         'bindings':{str(path.relative_to(ROOT)):sha(path)
                     for path in (CHAR,PHASE)},
         'boundary':'One complete radical-zero scalar target coordinate only. '
                    'Other 16 scalar target dimensions and theta10 source map open.'}
    OUT.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'weight_columns':len(columns),'rank':rank,
                      'support':len(physical),'coordinate_mask':pivot}),flush=True)


if __name__=='__main__':main()
