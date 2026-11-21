#!/usr/bin/env python3
"""Compare finished direct-forward j6 controls with compact adjoint sectors."""
import argparse
import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('k',type=int,choices=(6,7))
    parser.add_argument('branch',choices=('36','84p','84n','126'))
    parser.add_argument('copy',type=int)
    parser.add_argument('target',choices=('16','128'))
    args=parser.parse_args()
    direct=BASE/f'theta12_direct_k{args.k}_{args.branch}_copy{args.copy}_j6_{args.target}.json'
    compact=BASE/f'theta12_symbol_k{args.k}_{args.branch}_j6_{args.target}_compact_v1.json'
    a,b=json.loads(direct.read_text()),json.loads(compact.read_text())
    assert a['passed'] and b['passed']
    expected=[[Fraction(*part) for part in pair]
              for pair in b['projected_values_rational_pairs'][args.copy]]
    actual=[[Fraction(*part) for part in pair]
            for pair in a['projected_d0_values_rational_pairs']]
    assert actual==expected
    assert any(any(pair) for pair in actual)
    out=BASE/f'theta12_j6_forward_reconcile_k{args.k}_{args.branch}_copy{args.copy}_{args.target}_v1.json'
    report={'schema':'direct-splitting-fourform330-theta12-j6-forward-reconcile-v1',
            'passed':True,'k':args.k,'branch':args.branch,'copy':args.copy,
            'target_type':args.target,'target_complex_rows':len(actual),
            'direct_source_records':a['source_records_checked'],
            'all_coordinates_equal':True,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (direct,compact)},
            'boundary':'One exact physical-forward control of one compact j6 symbol column, not a whole-block audit.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'records':a['source_records_checked']}))


if __name__=='__main__':main()
