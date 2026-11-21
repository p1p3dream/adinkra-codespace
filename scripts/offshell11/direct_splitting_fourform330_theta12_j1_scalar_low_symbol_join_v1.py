#!/usr/bin/env python3
"""Join theta12 j1 scalar response to the certified j0..3 low symbol."""
import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta12_j1_scalar_low_symbol_join_v1.json'
BRANCHES=(('36','36'),('84','84p'),('84','84n'),('126','126'))


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def q(pair):return Fraction(*pair)


def main():
    old_path=BASE/'theta12_necessary_j012_rank.json'
    producer_path=BASE/'theta12_j0123_42term_joint_36_84p_84n_126.json'
    pre_path=BASE/'theta12_lift_preflight.json'
    target_path=BASE/'theta12_scalar_target_theta10_j1_basis_v1.json'
    old,producer,pre,target=[json.loads(p.read_text()) for p in
                             (old_path,producer_path,pre_path,target_path)]
    assert all(x['passed'] for x in (old,producer,pre,target))
    paths=[old_path,producer_path,pre_path,target_path]
    assert len(old['matrix_rows'])==160 and len(old['source_labels'])==120
    assert len(producer['source_labels'])==249
    columns={tuple(label):[q(row[col]) for row in old['matrix_rows']]+[Fraction(0)]*232
             for col,label in enumerate(old['source_labels'])}
    blocks={};offset=0
    for j in range(4):
        for typ in ('16','128'):
            count=pre['theta11_target_by_radical_degree'][j][typ]
            if not count:continue
            pair_path=BASE/f'theta11_pair_j{j}_{typ}.json'
            pair=json.loads(pair_path.read_text())
            n=pair['paired_invariant_target_dimension']
            blocks[j,typ]=(offset,n)
            offset+=2*n
            paths.append(pair_path)
    assert offset==392
    for k in (3,4):
        for typ,branch in BRANCHES:
            count=pre['theta12_source_by_radical_degree'][k][typ]
            if not count:continue
            if k==4:
                for copy in range(count):columns[k,typ,branch,copy]=[Fraction(0)]*392
            for target_type in ('16','128'):
                path=BASE/f'theta12_adjoint_k{k}_{branch}_j3_{target_type}.json'
                data=json.loads(path.read_text())
                assert data['passed'] and data['copies']==list(range(count))
                start,n=blocks[3,target_type]
                for copy,values in enumerate(data['projected_d0_values_rational_pairs']):
                    assert len(values)==n
                    for i,(real,imag) in enumerate(values):
                        columns[k,typ,branch,copy][start+2*i]=q(real)
                        columns[k,typ,branch,copy][start+2*i+1]=q(imag)
                paths.append(path)
    assert len(columns)==249
    assert [list(key) for key in columns]==producer['source_labels']
    scalar={key:(Fraction(0),Fraction(0)) for key in columns}
    sector_summary=[]
    for k in (1,2,3):
        for typ,branch in BRANCHES:
            path=BASE/f'theta12_j1_scalar_source_k{k}_{branch}_v1.json'
            data=json.loads(path.read_text())
            assert data['passed'] and data['source_radical_degree']==k
            count=pre['theta12_source_by_radical_degree'][k][typ]
            assert len(data['scalar_values_rational_pairs'])==count
            for copy,pair in enumerate(data['scalar_values_rational_pairs']):
                scalar[k,typ,branch,copy]=(q(pair[0]),q(pair[1]))
            sector_summary.append({'k':k,'branch':branch,'channels':count,
                                   'nonzero':sum(bool(q(pair[0]) or q(pair[1]))
                                                 for pair in data['scalar_values_rational_pairs'])})
            paths.append(path)
    # A complex scalar pivot has separate real and imaginary response rows.
    # Work over the rational field, which is the same exact field as the saved
    # 392 real symbol rows.
    pivots={};relations=[]
    for key,column in columns.items():
        remaining={i:value for i,value in enumerate(column) if value}
        combination={key:Fraction(1)}
        while remaining:
            lead=min(remaining)
            entry=pivots.get(lead)
            if entry is None:
                scale=remaining[lead]
                pivots[lead]=({i:value/scale for i,value in remaining.items()},
                              {k:value/scale for k,value in combination.items()})
                break
            row,owner=entry;scale=remaining[lead]
            for i,value in row.items():
                new=remaining.get(i,0)-scale*value
                if new:remaining[i]=new
                else:remaining.pop(i,None)
            for old_key,value in owner.items():
                new=combination.get(old_key,0)-scale*value
                if new:combination[old_key]=new
                else:combination.pop(old_key,None)
        else:
            response=tuple(sum(coefficient*scalar[k][part]
                               for k,coefficient in combination.items())
                           for part in (0,1))
            if any(response):relations.append((combination,response))
    assert len(pivots)==185 and len(relations)<=64
    first=None
    if relations:
        combo,response=relations[0]
        assert all(sum(coefficient*columns[key][row] for key,coefficient in combo.items())==0
                   for row in range(392))
        assert response==tuple(sum(coefficient*scalar[key][part]
                                   for key,coefficient in combo.items())
                               for part in (0,1))
        first={'support':[[list(key),[coefficient.numerator,coefficient.denominator]]
                          for key,coefficient in combo.items()],
               'scalar_response':[[value.numerator,value.denominator] for value in response]}
    report={'schema':'direct-splitting-fourform330-theta12-j1-scalar-low-symbol-join-v1',
            'passed':True,'source_channels':249,'target_real_rows':392,
            'exact_low_symbol_rank':len(pivots),'low_symbol_kernel_dimension':249-len(pivots),
            'nonzero_scalar_relations':len(relations),
            'first_scalar_positive_low_symbol_relation':first,
            'sector_summary':sector_summary,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in paths},
            'boundary':'Tests the theta10 j1 scalar row on the necessary j0..3 low-symbol kernel. Higher symbol rows and the theta14 first lift are not included.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'rank':len(pivots),'nonzero_relations':len(relations),
                      'first_support':len(first['support']) if first else 0,
                      'first_response':first['scalar_response'] if first else None}))


if __name__=='__main__':main()
