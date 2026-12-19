#!/usr/bin/env python3
"""Test exact source-complete scalar identities on one k6 correction branch."""
import argparse
import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
IDENTITY=BASE/'theta12_j3_j5_k6_source_prefix_exact_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('branch',choices=('36','84p','84n','126'))
    args=parser.parse_args()
    identities=json.loads(IDENTITY.read_text())
    assert identities['passed'] and len(identities['two_scalar_row_identities'])==2
    weights=[[Fraction(0)]*528 for _ in range(2)]
    for coordinate,item in enumerate(identities['two_scalar_row_identities']):
        for row,numerator,denominator in item['terms']:
            if row>=1860:weights[coordinate][row-1860]=Fraction(numerator,denominator)
    responses=None;paths=[IDENTITY]
    for target,start,count in (('16',0,104),('128',208,160)):
        path=BASE/f'theta14_correction_k6_{args.branch}_j5_{target}_compact_v1.json'
        data=json.loads(path.read_text());paths.append(path)
        assert data['passed'] and data['target_rows']==count
        if responses is None:responses=[[Fraction(0)]*2 for _ in data['copies']]
        else:assert len(responses)==len(data['copies'])
        for copy,values in enumerate(data['projected_values_rational_pairs']):
            for i,(re,im) in enumerate(values):
                real,imag=Fraction(*re),Fraction(*im)
                for coordinate in range(2):
                    responses[copy][coordinate]+=(
                        weights[coordinate][start+2*i]*real+
                        weights[coordinate][start+2*i+1]*imag)
    out=BASE/f'theta12_j3_j5_k6_correction_prefix_dual_{args.branch}_v1.json'
    report={'schema':'direct-splitting-fourform330-theta12-j3-j5-k6-correction-prefix-dual-v1',
            'passed':True,'branch':args.branch,'copies':len(responses),
            'nonzero_copies':sum(any(row) for row in responses),
            'first_nonzero':next(({'copy':i,'responses':[[x.numerator,x.denominator]
                                                       for x in row]}
                                  for i,row in enumerate(responses) if any(row)),None),
            'dual_responses':[[[x.numerator,x.denominator] for x in row]
                              for row in responses],
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in paths},
            'boundary':'Tests one chosen source-complete identity pair on k6 corrections. Nonzero response does not exclude other full-gate identities.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'branch':args.branch,'nonzero':report['nonzero_copies']}))


if __name__=='__main__':main()
