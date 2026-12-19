#!/usr/bin/env python3
"""Complete physical pivots for target-grade-eleven symbol and first lift."""
import argparse
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta11_pair_sector as pair_sector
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
    parser.add_argument('degree',type=int,choices=(11,13))
    parser.add_argument('label',choices=('16','128'))
    args=parser.parse_args();degree=args.degree;label=args.label
    path=(BASE/f'theta11_target_highest_compact_j11_{label}_v1.json' if degree==11
          else BASE/f'theta13_first_lift_highest_compact_k11_{label}_v1.json')
    binary=path.with_suffix('.bin')
    highest=json.loads(path.read_text())
    pre=json.loads(PRE.read_text())
    part='theta11_symbol_target' if degree==11 else 'theta13_first_lift_target'
    expected=pre['radical_graded_counts'][part][11][label]
    assert highest['passed'] and highest['multiplicity']==expected
    assert highest['basis_binary_sha256']==sha(binary)
    compact=read_compact(binary)
    columns=columns_at_weight(degree,11,TARGET_TYPES[label])
    assert len(columns)==compact['width']
    choices=[None]*expected
    for col,key in enumerate(columns):
        owners=[(copy,vector[col]) for copy,vector in enumerate(compact['vectors'])
                if vector[col]]
        if len(owners)!=1:continue
        copy,coefficient=owners[0]
        candidate=(abs(coefficient),key,coefficient)
        if choices[copy] is None or candidate<choices[copy]:choices[copy]=candidate
    phase_path=batch.PHASE
    phase=json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g,c,_=scalar.frame();maps=image.spinor_maps(g,c,phase,charge.charge_dual())
    pivots=[];product=1
    for copy,choice in enumerate(choices):
        assert choice is not None,copy
        _,(radical,active),coefficient=choice
        if degree==11:
            mask,physical_phase=pair_sector.mapped_mask(radical,active,maps)
        else:
            parts=[maps[0][i] for i in radical]+[maps[1][i] for i in active]
            labels=[i for i,_ in parts]
            orientation=image.sign(labels);assert orientation
            value=complex(orientation)
            for _,factor in parts:value*=complex(*factor)
            mask=sum(1<<i for i in labels)
            physical_phase=image.gaussian(value)
        assert mask.bit_count()==degree and (mask&65535).bit_count()==11
        product*=coefficient
        pivots.append({'copy':copy,'radical':radical,'active':active,
                       'abstract_coefficient':coefficient,'physical_mask':mask,
                       'physical_phase':list(physical_phase)})
    assert len({p['physical_mask'] for p in pivots})==expected
    w=json.loads(batch.W.read_text())
    spin_copies=len(w['highest_covectors'][label]['covector_rows'])
    assert spin_copies==(4 if label=='16' else 2)
    out=(BASE/f'theta11_pair_j11_{label}.json' if degree==11 else
         BASE/f'theta13_first_lift_pair_j11_{label}_v1.json')
    report={'schema':'direct-splitting-fourform330-theta12-j11-pair-v1',
            'passed':True,'degree':degree,'radical_degree':11,'target_type':label,
            'W320_highest_copies':spin_copies,
            'exterior_highest_copies':expected,
            'paired_invariant_target_dimension':spin_copies*expected,
            'exterior_pivot_rows':pivots,
            'exterior_pivot_minor_diagonal_product':product,
            'bindings':{str(p.relative_to(ROOT)):sha(p) for p in
                        (path,binary,PRE,phase_path,batch.W,Path(__file__))},
            'boundary':'Complete physical pivot pairing only. No symbol image, momentum residual or first lift.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),
                      'sha256':sha(out),'target_complex':spin_copies*expected,
                      'unique_pivots':expected}))


if __name__=='__main__':main()
