#!/usr/bin/env python3
"""Independent sectorwise replay of the whole theta12 j1 scalar row identity."""
import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
EXACT=BASE/'theta12_whole_low_gate_exact_v1.json'
OUT=BASE/'theta12_whole_low_gate_independent_v1.json'
BRANCHES=(('36','36'),('84','84p'),('84','84n'),('126','126'))


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def q(pair):return Fraction(*pair)


def main():
    exact=json.loads(EXACT.read_text())
    assert exact['passed'] and exact['scalar_row_identity_support']==92
    old_path=BASE/'theta12_necessary_j012_rank.json'
    producer_path=BASE/'theta12_j0123_42term_joint_36_84p_84n_126.json'
    fixed_path=BASE/'theta12_witness_first_lift_j123_gate_v1.json'
    scalar_target_path=BASE/'theta12_scalar_target_theta10_j1_basis_v1.json'
    old,producer,fixed,scalar_target=[json.loads(p.read_text()) for p in
                                      (old_path,producer_path,fixed_path,scalar_target_path)]
    assert all(x['passed'] for x in (old,producer,fixed,scalar_target))
    symbol_labels=[tuple(x) for x in old['target_row_labels']]
    assert len(symbol_labels)==160
    symbol_labels.extend((3,typ,i,part)
                         for typ,count in (('16',48),('128',68))
                         for i in range(count) for part in ('re','im'))
    assert len(symbol_labels)==392
    lift_labels=[tuple(x) for x in fixed['target_row_labels']]
    assert len(lift_labels)==304
    symdual=defaultdict(lambda:[Fraction(0),Fraction(0)])
    liftdual=defaultdict(lambda:[Fraction(0),Fraction(0)])
    for item in exact['scalar_row_identity']:
        row=item['row'];value=Fraction(item['numerator'],item['denominator'])
        j,typ,i,part=(symbol_labels[row] if row<392 else lift_labels[row-392])
        holder=symdual if row<392 else liftdual
        holder[j,typ,i][0 if part=='re' else 1]+=value
    assert len(exact['scalar_row_identity'])==92
    paths={EXACT,old_path,producer_path,fixed_path,scalar_target_path}
    checked_source=0;nonzero_scalar=0
    for k,typ,branch,copy in map(tuple,producer['source_labels']):
        response=Fraction(0)
        for j in (k-1,k):
            if j not in (0,1,2,3):continue
            for target_type in ('16','128'):
                path=BASE/f'theta12_adjoint_k{k}_{branch}_j{j}_{target_type}.json'
                if not path.exists():continue
                data=json.loads(path.read_text());paths.add(path)
                for i,(re,im) in enumerate(data['projected_d0_values_rational_pairs'][copy]):
                    weight_re,weight_im=symdual[j,target_type,i]
                    response+=weight_re*q(re)+weight_im*q(im)
        if k in (1,2,3):
            for target_type in ('16','128'):
                path=BASE/f'theta12_momentum_all_k{k}_{branch}_j{k}_{target_type}_v1.json'
                data=json.loads(path.read_text());paths.add(path)
                for i,(re,im) in enumerate(data['projected_momentum_values_rational_pairs'][copy]):
                    weight_re,weight_im=liftdual[k,target_type,i]
                    response+=weight_re*q(re)+weight_im*q(im)
            scalar_path=BASE/f'theta12_j1_scalar_source_k{k}_{branch}_v1.json'
            data=json.loads(scalar_path.read_text());paths.add(scalar_path)
            scalar_re,scalar_im=map(q,data['scalar_values_rational_pairs'][copy])
            assert scalar_im==0
            target=scalar_re
        else:target=Fraction(0)
        assert response==target,(k,branch,copy,response,target)
        nonzero_scalar+=bool(target)
        checked_source+=1
    assert checked_source==249 and nonzero_scalar==38
    checked_correction=0
    for k,typ,branch,copy in map(tuple,fixed['source_labels']):
        response=Fraction(0)
        for j in (k-1,k):
            if j not in (1,2,3):continue
            for target_type in ('16','128'):
                path=BASE/f'theta14_correction_k{k}_{branch}_j{j}_{target_type}_v1.json'
                data=json.loads(path.read_text());paths.add(path)
                for i,(re,im) in enumerate(data['projected_d0_values_rational_pairs'][copy]):
                    weight_re,weight_im=liftdual[j,target_type,i]
                    response+=weight_re*q(re)+weight_im*q(im)
        assert response==0,(k,branch,copy,response)
        checked_correction+=1
    assert checked_correction==208
    canaries=[]
    for k,branch,j,target_type in ((1,'84p',1,'16'),(2,'126',1,'16'),
                                   (3,'84n',2,'16'),(4,'126',3,'16')):
        path=BASE/f'theta14_correction_forward_k{k}_{branch}_j{j}_{target_type}_copy0_v1.json'
        data=json.loads(path.read_text());assert data['passed'] and data['action_hits']>0
        canaries.append(path);paths.add(path)
    for k,branch,target_type in ((1,'84p','16'),(2,'126','16'),(3,'84n','16')):
        path=BASE/f'theta12_momentum_forward_k{k}_{branch}_j{k}_{target_type}_copy0_v1.json'
        data=json.loads(path.read_text());assert data['passed'] and data['action_hits']>0
        canaries.append(path);paths.add(path)
    report={'schema':'direct-splitting-fourform330-theta12-whole-low-gate-independent-v1',
            'passed':True,'scalar_identity_terms':92,
            'source_columns_exactly_checked':checked_source,
            'nonzero_scalar_source_columns':nonzero_scalar,
            'correction_columns_exactly_checked':checked_correction,
            'direct_original_forward_canaries':len(canaries),
            'all_457_scalar_row_identity_residuals_zero':True,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in paths},
            'boundary':'Independent sectorwise exact replay of the scalar row as a combination of selected p0 symbol and first-lift equations, including every source/correction channel that can reach those rows. Excludes j1 scalar for any regular theta12 first lift in the strict parent, not all scalar grades, other parents or off-shell formulation.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'source':checked_source,'correction':checked_correction,
                      'nonzero_scalar':nonzero_scalar}))


if __name__=='__main__':main()
