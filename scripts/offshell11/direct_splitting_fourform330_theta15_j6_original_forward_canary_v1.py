#!/usr/bin/env python3
"""Original-forward physical control of a second-order grade-six block."""
import argparse
import hashlib
import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta4_image as bridge
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as charge
import direct_splitting_fourform330_theta10_source_abi_independent_audit as abi
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch
from direct_splitting_fourform330_theta12_first_lift_compact_reconstruct_v1 import (
    read_compact,columns_at_weight,SOURCE_TYPES)
from direct_splitting_fourform330_theta15_theta16_j6_active_hodge_bridge_v1 import (
    hodge,charge_signs)

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('mode',choices=('momentum14','correction16'))
    parser.add_argument('branch',choices=('36','84p','84n','126'))
    parser.add_argument('target',choices=('16','128'))
    parser.add_argument('copy',type=int)
    args=parser.parse_args()
    label='84' if args.branch.startswith('84') else args.branch
    source_degree,k=(14,6) if args.mode=='momentum14' else (16,7)
    old_degree=14
    source_path=BASE/f'theta14_first_lift_highest_compact_k{k}_{label}_v1.json'
    binary=source_path.with_suffix('.bin')
    source=json.loads(source_path.read_text());assert source['passed']
    assert 0<=args.copy<source['multiplicity']
    assert source['basis_binary_sha256']==sha(binary)
    compact=read_compact(binary)
    columns=columns_at_weight(old_degree,k,SOURCE_TYPES[label])
    assert len(columns)==compact['width']
    signs=charge_signs()
    seed=[]
    for (radical,active),coefficient in zip(columns,compact['vectors'][args.copy]):
        if not coefficient:continue
        if source_degree==16:
            active,hsign=hodge(active,signs)
            coefficient*=hsign
        seed.append([list(radical),list(active),coefficient])
    assert seed and all(len(r)+len(a)==source_degree for r,a,_ in seed)
    pair_path=BASE/f'theta15_second_lift_pair_j6_{args.target}_v1.json'
    pair=json.loads(pair_path.read_text());assert pair['passed']
    w=json.loads(batch.W.read_text());_,inverse=batch.probe.actions()
    paction={rho:(beta,sign) for beta,rho,sign in
             json.loads((BASE/'theta12_lift_preflight.json').read_text())['momentum_active_spinor_entries']}
    query=defaultdict(list)
    for spin_copy,covector in enumerate(w['highest_covectors'][args.target]['covector_rows']):
        for ext_copy,pivot in enumerate(pair['exterior_pivot_rows']):
            rowid=spin_copy*pair['exterior_highest_copies']+ext_copy
            tmask=pivot['physical_mask']
            for flat,wr,wi in covector:
                a,alpha=divmod(flat,32)
                if args.mode=='momentum14':
                    moves=[]
                    for rho,(beta,psign) in paction.items():
                        if not tmask>>rho&1:continue
                        smask=tmask^(1<<rho)
                        moves.append((smask,rho,beta,psign))
                else:
                    moves=[(tmask|(1<<beta),beta,beta,1)
                           for beta in range(32) if not tmask>>beta&1]
                for smask,slot,beta,psign in moves:
                    orientation=-1 if (smask&((1<<slot)-1)).bit_count()&1 else 1
                    for form,ar,ai in inverse[a,alpha,beta]:
                        re,im=abi.multiply((wr,wi),(ar,ai))
                        re*=orientation*psign;im*=orientation*psign
                        if re or im:query[form,smask].append((rowid,re,im))
    g,c,_=scalar.frame()
    phase_path=batch.PHASE
    phase=json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    maps=bridge.spinor_maps(g,c,phase,charge.charge_dual())
    _,tensor=lowering.transport(label,[{'radical_degree':k,'copy':args.copy,'seed':seed}])
    external,_=abi.external_rows(label,args.branch)
    assert len(tensor)==len(external)
    values=[[Fraction(0),Fraction(0)] for _ in range(pair['paired_invariant_target_dimension'])]
    records=hits=0
    for ext,entry in enumerate(tensor):
        for radical,active,numerator,denominator in entry[0]:
            records+=1
            mask,spin=abi.physical_spin_word(radical,active,maps)
            for form,extphase in external[ext]:
                for rowid,ar,ai in query.get((form,mask),()):
                    re,im=abi.multiply(abi.multiply(spin,extphase),(ar,ai))
                    values[rowid][0]+=Fraction(numerator*re,denominator)
                    values[rowid][1]+=Fraction(numerator*im,denominator)
                    hits+=1
    if args.mode=='momentum14':
        image_path=BASE/f'theta14_momentum_k6_{args.branch}_j6_{args.target}_second_v1.json'
        field='projected_d1_values_rational_pairs'
    else:
        version=2 if args.branch=='126' else 1
        image_path=BASE/f'theta16_correction_k7_{args.branch}_j6_{args.target}_hodge_v{version}.json'
        field='projected_d0_values_rational_pairs'
    image=json.loads(image_path.read_text());assert image['passed']
    expected=[[Fraction(*part) for part in pair]
              for pair in image[field][args.copy]]
    assert values==expected and hits>0
    out=BASE/f'theta15_j6_original_forward_{args.mode}_{args.branch}_{args.target}_copy{args.copy}_v1.json'
    receipt={'schema':'direct-splitting-fourform330-theta15-j6-original-forward-canary-v1',
             'passed':True,'mode':args.mode,'branch':args.branch,
             'target_type':args.target,'copy':args.copy,
             'source_records_checked':records,'action_hits':hits,
             'all_projected_coordinates_equal':True,
             'nonzero_coordinates':sum(any(pair) for pair in values),
             'bindings':{str(p.relative_to(ROOT)):sha(p)
                         for p in (source_path,binary,pair_path,image_path,phase_path,
                                   batch.W,Path(__file__))},
             'boundary':'One original-forward physical column control, not a whole-block audit.'}
    out.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'records':records,'hits':hits,'nonzero':receipt['nonzero_coordinates']}))


if __name__=='__main__':main()
