#!/usr/bin/env python3
"""Independent all-target exact replay of a theta12 scalar-positive symbol."""
import hashlib
import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta12_j1_p0_witness_independent_v1.json'
BRANCHES=(('36','36'),('84','84p'),('84','84n'),('126','126'))


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def q(pair):return Fraction(*pair)


def main():
    witness_path=BASE/'theta12_j1_scalar_low_symbol_join_v1.json'
    pre_path=BASE/'theta12_lift_preflight.json'
    target_path=BASE/'theta12_scalar_target_theta10_j1_basis_v1.json'
    witness,pre,target=[json.loads(p.read_text()) for p in
                        (witness_path,pre_path,target_path)]
    assert all(d['passed'] for d in (witness,pre,target))
    terms=witness['first_scalar_positive_low_symbol_relation']['support']
    source={tuple(key):q(pair) for key,pair in terms}
    assert len(source)==33 and all(key[0] in (1,2,3) for key in source)
    assert max(key[0] for key in source)==3
    paths=[witness_path,pre_path,target_path]
    total_complex=0;checks=[]
    for j in range(12):
        for target_type in ('16','128'):
            multiplicity=pre['theta11_target_by_radical_degree'][j][target_type]
            if not multiplicity:continue
            count=(4 if target_type=='16' else 2)*multiplicity
            values=[[Fraction(0),Fraction(0)] for _ in range(count)]
            for typ,branch in BRANCHES:
                for k in (j,j+1):
                    copies=[copy for kk,tt,bb,copy in source
                            if (kk,tt,bb)==(k,typ,branch)]
                    if not copies:continue
                    path=BASE/f'theta12_adjoint_k{k}_{branch}_j{j}_{target_type}.json'
                    data=json.loads(path.read_text())
                    assert data['passed'] and len(data['projected_d0_values_rational_pairs'][0])==count
                    for copy in copies:
                        factor=source[k,typ,branch,copy]
                        for i,(real,imag) in enumerate(data['projected_d0_values_rational_pairs'][copy]):
                            values[i][0]+=factor*q(real)
                            values[i][1]+=factor*q(imag)
                    paths.append(path)
            assert all(pair==[0,0] for pair in values),(j,target_type)
            total_complex+=count
            checks.append({'target_radical_degree':j,'target_type':target_type,
                           'complex_coordinates':count,'zero':True,
                           'structural_zero':j>=4})
    assert total_complex==1200
    scalar=[Fraction(0),Fraction(0)]
    for k,typ,branch,copy in source:
        path=BASE/f'theta12_j1_scalar_source_k{k}_{branch}_v1.json'
        data=json.loads(path.read_text())
        factor=source[k,typ,branch,copy]
        for part,pair in enumerate(data['scalar_values_rational_pairs'][copy]):
            scalar[part]+=factor*q(pair)
        paths.append(path)
    assert scalar==[506880,0]
    for k,branch in ((1,'84p'),(2,'36'),(2,'126'),(3,'84n')):
        path=BASE/f'theta12_j1_scalar_forward_k{k}_{branch}_copy0_v1.json'
        d=json.loads(path.read_text())
        assert d['passed'] and d['adjoint_equal'] and d['action_hits']>0
        paths.append(path)
    # A single source-coefficient mutation must break at least one target row.
    first=next(iter(source));mutation_detected=False
    for j in (first[0]-1,first[0]):
        for target_type in ('16','128'):
            path=BASE/f'theta12_adjoint_k{first[0]}_{first[2]}_j{j}_{target_type}.json'
            if not path.exists():continue
            data=json.loads(path.read_text())
            if any(q(part) for pair in data['projected_d0_values_rational_pairs'][first[3]]
                   for part in pair):mutation_detected=True
    assert mutation_detected
    report={'schema':'direct-splitting-fourform330-theta12-j1-p0-witness-independent-v1',
            'passed':True,'source_terms':len(source),
            'source_radical_degrees':dict(Counter(str(key[0]) for key in source)),
            'theta11_target_complex_coordinates_checked':total_complex,
            'target_sector_checks':checks,
            'scalar_j1_coordinate':[[x.numerator,x.denominator] for x in scalar],
            'four_original_forward_source_canaries':True,
            'one_coefficient_mutation_detected':mutation_detected,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in set(paths)},
            'boundary':'Exact p=0 symbol and positive scalar for one theta12-leading strict fourform330 source. First momentum lift, C_sigma, intrinsic Fhat, physical quotient and off-shell closure remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'target_complex':total_complex,'scalar':str(scalar)}))


if __name__=='__main__':main()
