#!/usr/bin/env python3
"""Test partial j3 scalar identities against all omitted k6 leading sources."""
import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
IDENTITY=BASE/'theta12_j3_j5_16_partial_exact_v1.json'
OUT=BASE/'theta12_j3_j5_k6_source_dual_v1.json'
BRANCHES=(('36','36'),('84','84p'),('84','84n'),('126','126'))


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    identity=json.loads(IDENTITY.read_text())
    assert identity['passed'] and len(identity['two_scalar_row_identities'])==2
    weights=[[Fraction(0)]*452 for _ in range(2)]
    for coordinate,item in enumerate(identity['two_scalar_row_identities']):
        for row,numerator,denominator in item['terms']:
            if 748<=row<1200:weights[coordinate][row-748]=Fraction(numerator,denominator)
    assert all(any(row) for row in weights)
    result=[];paths=[IDENTITY]
    for label,branch in BRANCHES:
        count={'36':34,'84':51,'126':65}[label]
        columns=[[Fraction(0)]*2 for _ in range(count)]
        for target_type,start,n in (('16',0,96),('128',192,130)):
            path=BASE/f'theta12_adjoint_k6_{branch}_j5_{target_type}.json'
            data=json.loads(path.read_text());paths.append(path)
            assert data['passed'] and len(data['projected_d0_values_rational_pairs'])==count
            for copy,values in enumerate(data['projected_d0_values_rational_pairs']):
                assert len(values)==n
                for i,(re,im) in enumerate(values):
                    real,imag=Fraction(*re),Fraction(*im)
                    for coordinate in range(2):
                        columns[copy][coordinate]+=weights[coordinate][start+2*i]*real+weights[coordinate][start+2*i+1]*imag
        result.append({'branch':branch,'copies':count,
                       'nonzero_copies':sum(any(row) for row in columns),
                       'first_nonzero':next(({'copy':i,'responses':[[x.numerator,x.denominator]
                                                                   for x in row]}
                                             for i,row in enumerate(columns) if any(row)),None),
                       'all_responses':[[[x.numerator,x.denominator] for x in row]
                                        for row in columns]})
    report={'schema':'direct-splitting-fourform330-theta12-j3-j5-k6-source-dual-v1',
            'passed':True,'source_columns_checked':201,'two_partial_identities':2,
            'branches':result,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in paths},
            'boundary':'Exact test of chosen partial identities on omitted k6 leading sources. Nonzero response invalidates those identities, not all possible full-gate identities.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'nonzero_by_branch':[(x['branch'],x['nonzero_copies']) for x in result]}))


if __name__=='__main__':main()
