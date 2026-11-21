#!/usr/bin/env python3
"""Certify the active-spinor Hodge bridge for second-order grade six."""
import hashlib
import itertools
import json
import sys
from collections import deque
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import p06_grade24_h3_type768_highest_gate as spin
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as charge
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta15_theta16_j6_active_hodge_bridge_v1.json'
PRE=BASE/'theta15_theta16_character_preflight_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def orientation(items):
    return -1 if sum(items[i]>items[j] for i in range(len(items))
                     for j in range(i+1,len(items)))&1 else 1


def charge_signs():
    signs={0:1};queue=deque([0])
    while queue:
        i=queue.popleft()
        neighbors=[spin.spin_raise(i,root) for root in range(4)]
        neighbors.extend(j for j in range(16) for root in range(4)
                         if spin.spin_raise(j,root)==i)
        for j in neighbors:
            if j is None:continue
            if j in signs:assert signs[j]==-signs[i]
            else:signs[j]=-signs[i];queue.append(j)
    assert len(signs)==16 and all(signs[i]==signs[15-i] for i in range(16))
    return tuple(signs[i] for i in range(16))


def hodge(active,signs):
    dual=[15-i for i in active]
    complement=tuple(i for i in range(16) if i not in dual)
    coefficient=orientation(dual)*orientation(dual+list(complement))
    for i in active:coefficient*=signs[i]
    return complement,coefficient


def exterior_action(active,root,lower=False):
    out={}
    for slot,i in enumerate(active):
        if lower:
            choices=[j for j in range(16) if spin.spin_raise(j,root)==i]
        else:
            j=spin.spin_raise(i,root);choices=[] if j is None else [j]
        for j in choices:
            if j in active:continue
            moved=list(active);moved[slot]=j;key=tuple(sorted(moved))
            out[key]=out.get(key,0)+orientation(moved)
    return {key:value for key,value in out.items() if value}


def check_intertwiner(signs):
    checked=0
    for degree in range(17):
        for active in itertools.combinations(range(16),degree):
            partner,factor=hodge(active,signs)
            assert len(partner)==16-degree
            for root in range(4):
                for lower in (False,True):
                    left={key:factor*value for key,value in
                          exterior_action(partner,root,lower).items()}
                    right={}
                    for key,value in exterior_action(active,root,lower).items():
                        mapped,sign=hodge(key,signs)
                        right[mapped]=right.get(mapped,0)+value*sign
                    assert left==right,(active,root,lower)
                    checked+=1
    assert checked==8*(1<<16)
    return checked


def physical_pivot(radical,active,coefficient,maps):
    parts=[maps[0][i] for i in radical]+[maps[1][i] for i in active]
    labels=[i for i,_ in parts]
    sign=image.sign(labels)
    assert sign
    value=complex(sign)
    for _,factor in parts:value*=complex(*factor)
    return {'radical':list(radical),'active':list(active),
            'abstract_coefficient':coefficient,
            'physical_mask':sum(1<<i for i in labels),
            'physical_phase':list(image.gaussian(value))}


def main():
    pre=json.loads(PRE.read_text());assert pre['passed']
    signs=charge_signs();checks=check_intertwiner(signs)
    phase_path=batch.PHASE
    phase=json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g,c,_=scalar.frame();maps=image.spinor_maps(g,c,phase,charge.charge_dual())
    bindings={str(p.relative_to(ROOT)):sha(p) for p in
              (PRE,phase_path,batch.W,Path(__file__))}
    target={}
    for label in ('16','128'):
        pair_path=BASE/f'theta13_first_lift_pair_j6_{label}_v1.json'
        basis_path=BASE/f'theta13_first_lift_highest_compact_k6_{label}_v1.json'
        binary=basis_path.with_suffix('.bin')
        pair=json.loads(pair_path.read_text());basis=json.loads(basis_path.read_text())
        assert pair['passed'] and basis['passed']
        count=pre['theta15_second_lift_target'][6][label]
        assert count==basis['multiplicity']==pair['exterior_highest_copies']
        assert basis['basis_binary_sha256']==sha(binary)
        pivots=[]
        for old in pair['exterior_pivot_rows']:
            new_active,sign=hodge(old['active'],signs)
            row=physical_pivot(old['radical'],new_active,
                               old['abstract_coefficient']*sign,maps)
            row['copy']=old['copy'];pivots.append(row)
            assert row['physical_mask'].bit_count()==15
            assert (row['physical_mask']&65535).bit_count()==6
        assert len({p['physical_mask'] for p in pivots})==count
        target[label]={'exterior_highest_copies':count,
                       'paired_invariant_target_dimension':pair['paired_invariant_target_dimension'],
                       'source_weight_columns':basis['weight_columns'],
                       'pivots':pivots}
        for path in (pair_path,basis_path,binary):bindings[str(path.relative_to(ROOT))]=sha(path)
    correction={}
    for k,old_degree,stem in ((6,12,'source'),(7,14,'first_lift')):
        correction[str(k)]={}
        for label in ('36','84','126'):
            basis_path=BASE/f'theta{old_degree}_{stem}_highest_compact_k{k}_{label}_v1.json'
            binary=basis_path.with_suffix('.bin')
            basis=json.loads(basis_path.read_text());assert basis['passed']
            assert basis['multiplicity']==pre['theta16_second_correction_source'][k][label]
            assert basis['basis_binary_sha256']==sha(binary)
            correction[str(k)][label]={'multiplicity':basis['multiplicity'],
                                       'source_weight_columns':basis['weight_columns'],
                                       'old_degree':old_degree}
            for path in (basis_path,binary):bindings[str(path.relative_to(ROOT))]=sha(path)
    report={'schema':'direct-splitting-fourform330-theta15-theta16-j6-active-hodge-bridge-v1',
            'passed':True,'active_spinor_charge_signs':list(signs),
            'exterior_generator_intertwining_checks':checks,
            'target15_grade_six':target,'correction16_grades_six_and_seven':correction,
            'bindings':bindings,
            'boundary':'Exact Spin9 module bridge and complete grade-six highest-basis transfer only. No second-order defect, correction image or extension claim.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    pair_paths=[]
    for label,record in target.items():
        pair_path=BASE/f'theta15_second_lift_pair_j6_{label}_v1.json'
        pair_report={'schema':'direct-splitting-fourform330-theta15-j6-second-lift-pair-v1',
                     'passed':True,'radical_degree':6,'target_type':label,
                     'exterior_highest_copies':record['exterior_highest_copies'],
                     'W320_highest_copies':4 if label=='16' else 2,
                     'paired_invariant_target_dimension':record['paired_invariant_target_dimension'],
                     'exterior_pivot_rows':record['pivots'],
                     'bindings':{str(OUT.relative_to(ROOT)):sha(OUT)},
                     'boundary':'Complete detecting pivots for theta15 grade six. No second-order defect or extension.'}
        pair_path.write_text(json.dumps(pair_report,indent=2,sort_keys=True)+'\n')
        pair_paths.append(str(pair_path.relative_to(ROOT)))
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'checks':checks,'target_pivots':sum(len(x['pivots']) for x in target.values()),
                      'correction_grade7_channels':sum(x['multiplicity']*(2 if k=='84' else 1)
                                                       for k,x in correction['7'].items()),
                      'pair_paths':pair_paths}),flush=True)


if __name__=='__main__':main()
