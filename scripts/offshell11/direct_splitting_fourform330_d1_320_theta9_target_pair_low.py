#!/usr/bin/env python3
"""Nondegenerate invariant target pivots for low j0..2 theta9 sectors."""
import argparse
import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta9_pair_sector as pair
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
W=BASE/'theta9_w320_dual_pairing.json'
PHASE=ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('j',type=int,choices=(0,1,2,6,7,8,9))
    parser.add_argument('label',choices=('16','128'))
    args=parser.parse_args()
    highest_path=BASE/f'theta9_target_highest_j{args.j}_{args.label}.json'
    highest=json.loads(highest_path.read_text())
    w=json.loads(W.read_text())
    if not highest['passed'] or not w['passed']:
        raise AssertionError('highest/W covector')
    owner=defaultdict(list)
    for copy,seed in enumerate(highest['basis']):
        for radical,active,coefficient in seed:
            owner[tuple(radical),tuple(active)].append((copy,coefficient))
    phase=json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    g,c,h=scalar.frame()
    spinor=image.spinor_maps(g,c,phase,cd.charge_dual())
    pivots=[];product=1
    for copy in range(highest['multiplicity']):
        candidates=[(abs(items[0][1]),key,items[0][1])
                    for key,items in owner.items()
                    if len(items)==1 and items[0][0]==copy]
        if not candidates:raise AssertionError(('no singleton pivot',copy))
        _,(radical,active),coefficient=min(candidates)
        mask,phase_pair=pair.mapped_mask(radical,active,spinor)
        if (mask&65535).bit_count()!=args.j or mask.bit_count()!=9:
            raise AssertionError('physical target degree')
        product*=coefficient
        pivots.append({'copy':copy,'radical':radical,'active':active,
                       'abstract_coefficient':coefficient,
                       'physical_mask':mask,'physical_phase':list(phase_pair)})
    if len({x['physical_mask'] for x in pivots})!=len(pivots):
        raise AssertionError('pivot collision')
    wcopies=len(w['highest_covectors'][args.label]['covector_rows'])
    if wcopies!=(4 if args.label=='16' else 2):
        raise AssertionError('W branch multiplicity')
    out=BASE/f'theta9_target_pair_j{args.j}_{args.label}_low.json'
    report={'schema':'direct-splitting-fourform330-theta9-low-target-pair-v1',
            'passed':True,'radical_degree':args.j,'target_type':args.label,
            'W320_highest_copies':wcopies,
            'exterior_highest_copies':len(pivots),
            'paired_invariant_target_dimension':wcopies*len(pivots),
            'exterior_pivot_rows':pivots,
            'exterior_pivot_minor_diagonal_product':product,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (highest_path,W,PHASE)},
            'boundary':'Nondegenerate target coordinate pivots only. No momentum '
                       'defect or source-image rank is asserted.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'dimension':report['paired_invariant_target_dimension']}),flush=True)


if __name__=='__main__':main()
