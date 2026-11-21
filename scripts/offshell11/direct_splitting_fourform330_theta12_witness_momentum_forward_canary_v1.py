#!/usr/bin/env python3
"""Direct physical momentum-action control of a theta12 witness source column."""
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
import direct_splitting_fourform330_d1_320_theta10_momentum_pullback as pull
from direct_splitting_fourform330_theta12_first_lift_compact_reconstruct_v1 import (
    read_compact,columns_at_weight,SOURCE_TYPES)

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('k',type=int,choices=(1,2,3,4,5,6,7))
    parser.add_argument('branch',choices=('36','84p','84n','126'))
    parser.add_argument('target',choices=('16','128'))
    parser.add_argument('copy',type=int)
    args=parser.parse_args()
    label='84' if args.branch.startswith('84') else args.branch
    if args.k>=5:
        source_path=BASE/f'theta12_source_highest_compact_k{args.k}_{label}_v1.json'
        binary=BASE/f'theta12_source_highest_compact_k{args.k}_{label}_v1.bin'
    else:
        source_path=BASE/f'theta12_source_highest_fast_k{args.k}_{label}.json'
        if not source_path.exists():source_path=BASE/f'theta12_source_highest_k{args.k}_{label}.json'
    source=json.loads(source_path.read_text())
    assert source['passed'] and 0<=args.copy<source['multiplicity']
    if args.k>=5:
        assert source['basis_binary_sha256']==sha(binary)
        compact=read_compact(binary)
        columns=columns_at_weight(12,args.k,SOURCE_TYPES[label])
        seed=[[[*radical],[*active],coefficient]
              for (radical,active),coefficient in
              zip(columns,compact['vectors'][args.copy]) if coefficient]
    else:seed=source['basis'][args.copy]
    pair_path=BASE/f'theta13_first_lift_pair_j{args.k}_{args.target}_v1.json'
    pair=json.loads(pair_path.read_text())
    w=json.loads(batch.W.read_text())
    paction={rho:(beta,sign) for beta,rho,sign in
             json.loads((BASE/'theta12_lift_preflight.json').read_text())['momentum_active_spinor_entries']}
    _,inverse=batch.probe.actions()
    query=defaultdict(list)
    for spin_copy,covector in enumerate(w['highest_covectors'][args.target]['covector_rows']):
        for ext_copy,pivot in enumerate(pair['exterior_pivot_rows']):
            rowid=spin_copy*pair['exterior_highest_copies']+ext_copy
            tmask=pivot['physical_mask']
            for flat,wr,wi in covector:
                a,alpha=divmod(flat,32)
                for rho,(beta,psign) in paction.items():
                    if not tmask>>rho&1:continue
                    smask=tmask^(1<<rho)
                    orientation=-1 if (smask&((1<<rho)-1)).bit_count()&1 else 1
                    for form,ar,ai in inverse[a,alpha,beta]:
                        re,im=abi.multiply((wr,wi),(ar,ai))
                        re*=orientation*psign;im*=orientation*psign
                        if re or im:query[form,smask].append((rowid,re,im))
    g,c,h=scalar.frame()
    phase_path=batch.PHASE
    phase=json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    maps=bridge.spinor_maps(g,c,phase,charge.charge_dual())
    _,tensor=lowering.transport(label,[{'radical_degree':args.k,'copy':args.copy,
                                        'seed':seed}])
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
    if args.k>=5:
        image_path=BASE/f'theta12_momentum_k{args.k}_{args.branch}_j{args.k}_{args.target}_compact_v1.json'
        image=json.loads(image_path.read_text())
        expected=[[Fraction(*part) for part in pair]
                  for pair in image['projected_values_rational_pairs'][args.copy]]
    else:
        expected,_,_,_=pull.calculate(args.k,label,args.branch,args.k,args.target,
                                       [args.copy],degree=12,pair_path_override=pair_path)
        expected=expected[0]
    assert values==expected
    assert hits>0
    out=BASE/f'theta12_momentum_forward_k{args.k}_{args.branch}_j{args.k}_{args.target}_copy{args.copy}_v1.json'
    receipt={'schema':'direct-splitting-fourform330-theta12-momentum-forward-canary-v1',
             'passed':True,'k':args.k,'branch':args.branch,'target_type':args.target,
             'copy':args.copy,'source_records_checked':records,'action_hits':hits,
             'all_projected_coordinates_equal':True,
             'nonzero_coordinates':sum(any(pair) for pair in values),
             'bindings':{str(p.relative_to(ROOT)):sha(p)
                         for p in ((source_path,pair_path,phase_path,batch.W,binary,image_path)
                                   if args.k>=5 else (source_path,pair_path,phase_path,batch.W))},
             'boundary':'One direct physical momentum column, not a full fixed-witness physical expansion.'}
    out.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'records':records,'hits':hits,'nonzero':receipt['nonzero_coordinates']}))


if __name__=='__main__':main()
