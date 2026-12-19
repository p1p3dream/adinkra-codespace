#!/usr/bin/env python3
"""Complete invariant theta13 target pivot pairing for the theta12 first lift."""
import argparse
import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as charge
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch
from direct_splitting_fourform330_theta12_first_lift_compact_reconstruct_v1 import (
    read_compact,columns_at_weight,TARGET_TYPES)

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
PRE=BASE/'theta12_character_preflight_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('j',type=int,choices=(1,2,3,4,5,6,7))
    parser.add_argument('label',choices=('16','128'))
    args=parser.parse_args()
    path=(BASE/f'theta13_first_lift_highest_compact_k{args.j}_{args.label}_v1.json'
          if args.j>=4 else BASE/f'theta13_first_lift_highest_k{args.j}_{args.label}_v1.json')
    highest=json.loads(path.read_text())
    pre=json.loads(PRE.read_text())
    expected=pre['radical_graded_counts']['theta13_first_lift_target'][args.j][args.label]
    assert highest['passed'] and highest['multiplicity']==expected
    w=json.loads(batch.W.read_text())
    choices_by_copy=[]
    if args.j>=4:
        binary=BASE/f'theta13_first_lift_highest_compact_k{args.j}_{args.label}_v1.bin'
        assert highest['basis_binary_sha256']==sha(binary)
        compact=read_compact(binary)
        columns=columns_at_weight(13,args.j,TARGET_TYPES[args.label])
        assert len(columns)==compact['width']
        choices_by_copy=[None]*expected
        for col,key in enumerate(columns):
            owners=[(copy,vector[col]) for copy,vector in enumerate(compact['vectors'])
                    if vector[col]]
            if len(owners)!=1:continue
            copy,coefficient=owners[0]
            candidate=(abs(coefficient),key,coefficient)
            if choices_by_copy[copy] is None or candidate<choices_by_copy[copy]:
                choices_by_copy[copy]=candidate
    else:
        owner=defaultdict(list)
        for copy,seed in enumerate(highest['basis']):
            for radical,active,coefficient in seed:
                owner[tuple(radical),tuple(active)].append((copy,coefficient))
        for copy in range(expected):
            choices=[(abs(items[0][1]),key,items[0][1])
                     for key,items in owner.items() if len(items)==1 and items[0][0]==copy]
            choices_by_copy.append(min(choices) if choices else None)
    phase_path=batch.PHASE
    phase=json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g,c,h=scalar.frame();maps=image.spinor_maps(g,c,phase,charge.charge_dual())
    pivots=[]
    for copy in range(expected):
        choice=choices_by_copy[copy]
        assert choice is not None,copy
        _,(radical,active),coefficient=choice
        parts=[maps[0][i] for i in radical]+[maps[1][i] for i in active]
        labels=[i for i,_ in parts]
        orientation=image.sign(labels)
        assert orientation
        value=complex(orientation)
        for _,factor in parts:value*=complex(*factor)
        mask=sum(1<<i for i in labels)
        assert mask.bit_count()==13 and (mask&65535).bit_count()==args.j
        pivots.append({'copy':copy,'radical':radical,'active':active,
                       'abstract_coefficient':coefficient,'physical_mask':mask,
                       'physical_phase':list(image.gaussian(value))})
    assert len({p['physical_mask'] for p in pivots})==expected
    spin_copies=len(w['highest_covectors'][args.label]['covector_rows'])
    assert spin_copies==(4 if args.label=='16' else 2)
    out=BASE/f'theta13_first_lift_pair_j{args.j}_{args.label}_v1.json'
    report={'schema':'direct-splitting-fourform330-theta13-first-lift-pair-v1',
            'passed':True,'radical_degree':args.j,'target_type':args.label,
            'exterior_highest_copies':expected,'W320_highest_copies':spin_copies,
            'paired_invariant_target_dimension':expected*spin_copies,
            'exterior_pivot_rows':pivots,
            'bindings':{str(p.relative_to(ROOT)):sha(p)
                        for p in ((path,PRE,batch.W,phase_path,binary)
                                  if args.j>=4 else (path,PRE,batch.W,phase_path))},
            'boundary':'Complete invariant theta13 target detecting pivots only. No momentum defect or correction image.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'pivots':len(pivots),'paired_dimension':expected*spin_copies}))


if __name__=='__main__':main()
