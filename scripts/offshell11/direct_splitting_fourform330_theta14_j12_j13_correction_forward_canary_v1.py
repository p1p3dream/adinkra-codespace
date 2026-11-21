#!/usr/bin/env python3
"""Direct physical original-forward control of a theta14 correction column."""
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

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('k',type=int,choices=(12,13,14))
    parser.add_argument('branch',choices=('36','84p','84n','126'))
    parser.add_argument('j',type=int,choices=(12,13))
    parser.add_argument('target',choices=('16','128'))
    parser.add_argument('copy',type=int)
    args=parser.parse_args()
    assert args.k in (args.j,args.j+1)
    if args.j==13:assert args.target=='128'
    if args.k==14:assert args.branch!='126'
    label='84' if args.branch.startswith('84') else args.branch
    source_path=(BASE/f'theta14_first_lift_highest_compact_k{args.k}_{label}_v1.json'
                 if args.k>=5 else BASE/f'theta14_first_lift_highest_k{args.k}_{label}_v1.json')
    source=json.loads(source_path.read_text())
    assert source['passed'] and 0<=args.copy<source['multiplicity']
    if args.k>=5:
        binary=BASE/f'theta14_first_lift_highest_compact_k{args.k}_{label}_v1.bin'
        assert source['basis_binary_sha256']==sha(binary)
        compact=read_compact(binary)
        columns=columns_at_weight(14,args.k,SOURCE_TYPES[label])
        seed=[[[*radical],[*active],coefficient]
              for (radical,active),coefficient in
              zip(columns,compact['vectors'][args.copy]) if coefficient]
    else:seed=source['basis'][args.copy]
    pair_path=BASE/f'theta13_first_lift_pair_j{args.j}_{args.target}_v1.json'
    pair=json.loads(pair_path.read_text())
    w=json.loads(batch.W.read_text())
    _,inverse=batch.probe.actions()
    query=defaultdict(list)
    for spin_copy,covector in enumerate(w['highest_covectors'][args.target]['covector_rows']):
        for ext_copy,pivot in enumerate(pair['exterior_pivot_rows']):
            rowid=spin_copy*pair['exterior_highest_copies']+ext_copy
            tmask=pivot['physical_mask']
            for flat,wr,wi in covector:
                a,alpha=divmod(flat,32)
                for beta in range(32):
                    if tmask>>beta&1:continue
                    smask=tmask|(1<<beta)
                    orientation=-1 if (smask&((1<<beta)-1)).bit_count()&1 else 1
                    for form,ar,ai in inverse[a,alpha,beta]:
                        re,im=abi.multiply((wr,wi),(ar,ai))
                        re*=orientation;im*=orientation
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
    adj_path=(BASE/f'theta14_correction_k{args.k}_{args.branch}_j{args.j}_{args.target}_compact_v1.json'
              if args.j>=5 else
              BASE/f'theta14_correction_k5_{args.branch}_j4_{args.target}_compact_v1.json'
              if args.k==5 else
              BASE/f'theta14_correction_k{args.k}_{args.branch}_j{args.j}_{args.target}_v1.json')
    adj=json.loads(adj_path.read_text())
    field='projected_values_rational_pairs' if args.j>=5 else 'projected_d0_values_rational_pairs'
    expected=[[Fraction(*part) for part in pair]
              for pair in adj[field][args.copy]]
    assert values==expected
    assert hits>0
    out=BASE/f'theta14_correction_forward_k{args.k}_{args.branch}_j{args.j}_{args.target}_copy{args.copy}_v1.json'
    receipt={'schema':'direct-splitting-fourform330-theta14-correction-forward-canary-v1',
             'passed':True,'k':args.k,'branch':args.branch,'j':args.j,
             'target_type':args.target,'copy':args.copy,
             'source_records_checked':records,'action_hits':hits,
             'all_projected_coordinates_equal':True,
             'nonzero_coordinates':sum(any(pair) for pair in values),
             'bindings':{str(p.relative_to(ROOT)):sha(p)
                         for p in ((source_path,pair_path,adj_path,phase_path,batch.W,binary)
                                   if args.k>=5 else (source_path,pair_path,adj_path,phase_path,batch.W))},
             'boundary':'One exact direct-forward source column, not a whole correction-image audit.'}
    out.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'records':records,'hits':hits,'nonzero':receipt['nonzero_coordinates']}))


if __name__=='__main__':main()
