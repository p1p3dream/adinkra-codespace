#!/usr/bin/env python3
"""Injective physical pivots for the complete theta11 grade-eight target."""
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
from direct_splitting_fourform330_theta12_first_lift_compact_reconstruct_v1 import (
    read_compact,columns_at_weight,TARGET_TYPES)

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
PRE=BASE/'theta12_lift_preflight.json'
PHASE=ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
W=BASE/'theta9_w320_dual_pairing.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('label',choices=('16','128'))
    args=parser.parse_args();label=args.label
    highest_path=BASE/f'theta11_target_highest_compact_j8_{label}_v1.json'
    binary=highest_path.with_suffix('.bin')
    highest=json.loads(highest_path.read_text())
    pre=json.loads(PRE.read_text())
    expected=pre['theta11_target_by_radical_degree'][8][label]
    assert highest['passed'] and highest['radical_degree']==8
    assert highest['type']==label and highest['multiplicity']==expected
    assert highest['basis_binary_sha256']==sha(binary)
    compact=read_compact(binary)
    columns=columns_at_weight(11,8,TARGET_TYPES[label])
    assert len(columns)==compact['width']
    choices=[None]*expected
    for col,key in enumerate(columns):
        owners=[(copy,vector[col]) for copy,vector in enumerate(compact['vectors'])
                if vector[col]]
        if len(owners)!=1:continue
        copy,coefficient=owners[0]
        candidate=(abs(coefficient),key,coefficient)
        if choices[copy] is None or candidate<choices[copy]:choices[copy]=candidate
    phase=json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    g,c,_=scalar.frame();spinor=image.spinor_maps(g,c,phase,charge.charge_dual())
    pivots=[];product=1
    for copy,choice in enumerate(choices):
        assert choice is not None,copy
        _,(radical,active),coefficient=choice
        mask,physical_phase=pair_sector.mapped_mask(radical,active,spinor)
        assert mask.bit_count()==11 and (mask&65535).bit_count()==8
        product*=coefficient
        pivots.append({'copy':copy,'radical':radical,'active':active,
                       'abstract_coefficient':coefficient,'physical_mask':mask,
                       'physical_phase':list(physical_phase)})
    assert len({p['physical_mask'] for p in pivots})==expected
    w=json.loads(W.read_text())
    spin_copies=4 if label=='16' else 2
    assert len(w['highest_covectors'][label]['covector_rows'])==spin_copies
    out=BASE/f'theta11_pair_j8_{label}.json'
    report={'schema':'direct-splitting-fourform330-theta11-j8-target-pivots-v1',
            'passed':True,'radical_degree':8,'target_type':label,
            'W320_highest_copies':spin_copies,
            'exterior_highest_copies':expected,
            'paired_invariant_target_dimension':spin_copies*expected,
            'exterior_pivot_rows':pivots,
            'exterior_pivot_minor_diagonal_product':product,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (highest_path,binary,PRE,PHASE,W,Path(__file__))},
            'boundary':'Complete physical target pivot pairing at theta11 grade eight only. No symbol image, momentum residual or first lift.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),
                      'sha256':sha(out),'target_complex':spin_copies*expected,
                      'unique_pivots':expected}))


if __name__=='__main__':main()
