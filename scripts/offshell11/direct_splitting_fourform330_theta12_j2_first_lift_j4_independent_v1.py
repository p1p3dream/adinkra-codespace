#!/usr/bin/env python3
"""Independent sectorwise replay of the theta12 j2 scalar row identity."""
import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
EXACT=BASE/'theta12_j2_first_lift_j4_exact_v1.json'
OUT=BASE/'theta12_j2_first_lift_j4_independent_v1.json'
BRANCHES=(('36','36'),('84','84p'),('84','84n'),('126','126'))


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def q(pair):return Fraction(*pair)


def main():
    exact=json.loads(EXACT.read_text())
    assert exact['passed'] and exact['identity_support']==196
    old_path=BASE/'theta12_necessary_j012_rank.json'
    producer_path=BASE/'theta12_j0123_42term_joint_36_84p_84n_126.json'
    fixed_path=BASE/'theta12_witness_first_lift_j123_gate_v1.json'
    old,producer,fixed=[json.loads(path.read_text()) for path in
                        (old_path,producer_path,fixed_path)]
    assert all(x['passed'] for x in (old,producer,fixed))
    symbol_labels=[tuple(x) for x in old['target_row_labels']]
    symbol_labels.extend((3,typ,i,part)
                         for typ,count in (('16',48),('128',68))
                         for i in range(count) for part in ('re','im'))
    symbol_labels.extend((4,typ,i,part)
                         for typ,count in (('16',72),('128',106))
                         for i in range(count) for part in ('re','im'))
    assert len(symbol_labels)==748
    lift_labels=[tuple(x) for x in fixed['target_row_labels']]
    lift_labels.extend((4,typ,i,part)
                       for typ,count in (('16',72),('128',106))
                       for i in range(count) for part in ('re','im'))
    assert len(lift_labels)==660
    symdual=defaultdict(lambda:[Fraction(0),Fraction(0)])
    liftdual=defaultdict(lambda:[Fraction(0),Fraction(0)])
    for item in exact['j2_scalar_row_identity']:
        row=item['row'];value=Fraction(item['numerator'],item['denominator'])
        if row<392:holder=symdual;label=symbol_labels[row]
        elif row<696:holder=liftdual;label=lift_labels[row-392]
        elif row<1052:holder=symdual;label=symbol_labels[392+row-696]
        else:holder=liftdual;label=lift_labels[304+row-1052]
        j,typ,i,part=label
        holder[j,typ,i][0 if part=='re' else 1]+=value
    paths={EXACT,old_path,producer_path,fixed_path}
    cache={}
    def read(path):
        paths.add(path)
        if path not in cache:cache[path]=json.loads(path.read_text())
        assert cache[path]['passed']
        return cache[path]
    sources=[tuple(x) for x in producer['source_labels']]
    for k in (5,):
        for typ,branch in BRANCHES:
            count={'36':34,'84':47,'126':55}[typ]
            sources.extend((k,typ,branch,copy) for copy in range(count))
    assert len(sources)==432
    nonzero_scalar=0
    for k,typ,branch,copy in sources:
        response=Fraction(0)
        for j in (k-1,k):
            if j not in (0,1,2,3,4):continue
            for target_type in ('16','128'):
                path=(BASE/f'theta12_adjoint_k5_{branch}_j4_{target_type}_compact_v1.json'
                      if k==5 else BASE/f'theta12_adjoint_k{k}_{branch}_j{j}_{target_type}.json')
                if not path.exists():continue
                data=read(path)
                for i,(re,im) in enumerate(data['projected_d0_values_rational_pairs'][copy]):
                    weight_re,weight_im=symdual[j,target_type,i]
                    response+=weight_re*q(re)+weight_im*q(im)
        if k in (1,2,3,4):
            for target_type in ('16','128'):
                path=BASE/f'theta12_momentum_all_k{k}_{branch}_j{k}_{target_type}_v1.json'
                data=read(path)
                for i,(re,im) in enumerate(data['projected_momentum_values_rational_pairs'][copy]):
                    weight_re,weight_im=liftdual[k,target_type,i]
                    response+=weight_re*q(re)+weight_im*q(im)
        scalar=Fraction(0)
        if k in (2,3,4):
            path=BASE/f'theta12_j2_scalar_source_k{k}_{branch}_v1.json'
            data=read(path)
            re,im=data['scalar_pivot_values_rational_pairs'][copy]
            scalar=q(re)/2
            assert q(im)==0
        assert response==scalar,(k,branch,copy,response,scalar)
        nonzero_scalar+=bool(scalar)
    assert nonzero_scalar==68
    corrections=[tuple(x) for x in fixed['source_labels']]
    for k in (5,):
        for typ,branch in BRANCHES:
            count={'36':34,'84':47,'126':55}[typ]
            corrections.extend((k,typ,branch,copy) for copy in range(count))
    assert len(corrections)==391
    for k,typ,branch,copy in corrections:
        response=Fraction(0)
        for j in (k-1,k):
            if j not in (1,2,3,4):continue
            for target_type in ('16','128'):
                path=(BASE/f'theta14_correction_k5_{branch}_j4_{target_type}_compact_v1.json'
                      if k==5 else BASE/f'theta14_correction_k{k}_{branch}_j{j}_{target_type}_v1.json')
                data=read(path)
                for i,(re,im) in enumerate(data['projected_d0_values_rational_pairs'][copy]):
                    weight_re,weight_im=liftdual[j,target_type,i]
                    response+=weight_re*q(re)+weight_im*q(im)
        assert response==0,(k,branch,copy,response)
    report={'schema':'direct-splitting-fourform330-theta12-j2-first-lift-j4-independent-v1',
            'passed':True,'identity_support':196,
            'source_columns_checked':len(sources),'correction_columns_checked':len(corrections),
            'nonzero_scalar_source_columns':nonzero_scalar,
            'all_823_sectorwise_scalar_identity_residuals_zero':True,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in paths},
            'boundary':'Independent exact sectorwise replay of the j2 scalar row identity. No other theta12 scalar grades, changed parents, physical quotient or off-shell closure.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'source':len(sources),'correction':len(corrections),
                      'nonzero_scalar':nonzero_scalar}))


if __name__=='__main__':main()
