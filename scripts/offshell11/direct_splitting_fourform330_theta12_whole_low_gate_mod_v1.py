#!/usr/bin/env python3
"""Two-prime whole-source theta12 low-symbol plus first-lift scalar triage."""
import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta12_whole_low_gate_mod_v1.json'
BRANCHES=(('36','36'),('84','84p'),('84','84n'),('126','126'))


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def q(pair):return Fraction(*pair)


def rank_mod(rows,prime):
    pivots={}
    for row in rows:
        remaining={i:(x.numerator*pow(x.denominator,-1,prime))%prime
                   for i,x in enumerate(row) if x}
        while remaining:
            lead=min(remaining);old=pivots.get(lead)
            if old is None:
                scale=pow(remaining[lead],-1,prime)
                pivots[lead]={i:value*scale%prime for i,value in remaining.items()}
                break
            factor=remaining[lead]
            for i,value in old.items():
                new=(remaining.get(i,0)-factor*value)%prime
                if new:remaining[i]=new
                else:remaining.pop(i,None)
    return len(pivots)


def assemble():
    old_path=BASE/'theta12_necessary_j012_rank.json'
    producer_path=BASE/'theta12_j0123_42term_joint_36_84p_84n_126.json'
    pre_path=BASE/'theta12_character_preflight_v1.json'
    fixed_path=BASE/'theta12_witness_first_lift_j123_gate_v1.json'
    paths=[old_path,producer_path,pre_path,fixed_path]
    old,producer,pre,fixed=[json.loads(path.read_text()) for path in paths]
    assert all(x['passed'] for x in (old,producer,pre,fixed))
    source=[tuple(x) for x in producer['source_labels']]
    correction=[tuple(x) for x in fixed['source_labels']]
    assert len(source)==249 and len(correction)==208
    source_index={key:i for i,key in enumerate(source)}
    correction_index={key:i for i,key in enumerate(correction)}
    A=[[Fraction(0)]*249 for _ in range(392)]
    for col,label in enumerate(old['source_labels']):
        index=source_index[tuple(label)]
        for row,values in enumerate(old['matrix_rows']):A[row][index]=q(values[col])
    for k in (3,4):
        for typ,branch in BRANCHES:
            count=pre['radical_graded_counts']['theta12_leading_source'][k][typ]
            for target_type,start,rows in (('16',160,48),('128',256,68)):
                path=BASE/f'theta12_adjoint_k{k}_{branch}_j3_{target_type}.json'
                data=json.loads(path.read_text());paths.append(path)
                assert data['passed']
                for copy,values in enumerate(data['projected_d0_values_rational_pairs']):
                    assert len(values)==rows
                    index=source_index[k,typ,branch,copy]
                    for i,(re,im) in enumerate(values):
                        A[start+2*i][index]=q(re)
                        A[start+2*i+1][index]=q(im)
    assert A[0] and len(A)==392
    D=[[Fraction(0)]*249 for _ in range(304)]
    B=[[Fraction(0)]*208 for _ in range(304)]
    target_starts={(1,'16'):(0,4),(1,'128'):(8,8),
                   (2,'16'):(24,16),(2,'128'):(56,24),
                   (3,'16'):(104,44),(3,'128'):(192,56)}
    assert 192+2*56==304
    for j in (1,2,3):
        for target_type in ('16','128'):
            start,rows=target_starts[j,target_type]
            for typ,branch in BRANCHES:
                k=j
                path=BASE/f'theta12_momentum_all_k{k}_{branch}_j{j}_{target_type}_v1.json'
                data=json.loads(path.read_text());paths.append(path)
                assert data['passed']
                for copy,values in enumerate(data['projected_momentum_values_rational_pairs']):
                    assert len(values)==rows
                    col=source_index[k,typ,branch,copy]
                    for i,(re,im) in enumerate(values):
                        D[start+2*i][col]=q(re);D[start+2*i+1][col]=q(im)
            for k in (j,j+1):
                for typ,branch in BRANCHES:
                    path=BASE/f'theta14_correction_k{k}_{branch}_j{j}_{target_type}_v1.json'
                    data=json.loads(path.read_text());paths.append(path)
                    assert data['passed']
                    for copy,values in enumerate(data['projected_d0_values_rational_pairs']):
                        assert len(values)==rows
                        col=correction_index[k,typ,branch,copy]
                        for i,(re,im) in enumerate(values):
                            B[start+2*i][col]=q(re);B[start+2*i+1][col]=q(im)
    scalar=[Fraction(0)]*249;scalar_im=[Fraction(0)]*249
    for k in (1,2,3):
        for typ,branch in BRANCHES:
            path=BASE/f'theta12_j1_scalar_source_k{k}_{branch}_v1.json'
            data=json.loads(path.read_text());paths.append(path)
            for copy,(re,im) in enumerate(data['scalar_values_rational_pairs']):
                index=source_index[k,typ,branch,copy]
                scalar[index]=q(re);scalar_im[index]=q(im)
    assert any(scalar) and not any(scalar_im)
    joint=[row+[Fraction(0)]*208 for row in A]+[
        D[i]+B[i] for i in range(304)]
    scalar_joint=scalar+[Fraction(0)]*208
    return joint,scalar_joint,paths,source,correction


def main():
    joint,scalar_joint,paths,source,correction=assemble()
    results=[]
    for prime in (65519,65521):
        base=rank_mod(joint,prime)
        augmented=rank_mod([*joint,scalar_joint],prime)
        results.append({'prime':prime,'joint_rank':base,
                        'scalar_augmented_rank':augmented})
    report={'schema':'direct-splitting-fourform330-theta12-whole-low-gate-mod-v1',
            'passed':True,'source_columns':249,'correction_columns':208,
            'symbol_real_rows':392,'first_lift_real_rows':304,
            'two_prime_results':results,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in set(paths)},
            'boundary':'Two-prime triage of the whole low-grade source-plus-correction necessary gate. Modular ranks are not a characteristic-zero theorem. Higher symbol and first-lift target grades omitted.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'results':results}))


if __name__=='__main__':main()
