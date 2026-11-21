#!/usr/bin/env python3
"""Construct all k6 highest bases by exact factor swap of sealed k2 bases."""
import hashlib
import json
from pathlib import Path

import direct_splitting_fourform330_d1_theta8_swap_k4_independent_audit as audit

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    summary={}
    for label,target in audit.TARGETS.items():
        old=BASE/f'theta8_highest_k2_{label}.json'
        source=json.loads(old.read_text())
        if not source['passed'] or source['radical_degree']!=2:
            raise AssertionError('source highest')
        columns2=audit.weight_columns(2,target)
        columns6=audit.weight_columns(6,target)
        if len(columns2)!=len(columns6)!=source['weight_columns']:
            raise AssertionError('weight column mismatch')
        indices6={column:i for i,column in enumerate(columns6)}
        permutation=[indices6[a,r] for r,a in columns2]
        if len(set(permutation))!=len(permutation):
            raise AssertionError('nonbijective swap')
        rows2=audit.raising_rows(columns2)
        rows6=audit.raising_rows(columns6)
        if len(rows2)!=len(rows6)!=source['raising_rows']:
            raise AssertionError('raising row mismatch')
        for (root,r,a),row in rows2.items():
            partner=(root,a,r)
            if {permutation[col]:value for col,value in row.items()}!=rows6[partner]:
                raise AssertionError(('raising swap',label,root,r,a))
        basis=[[[a,r,value] for r,a,value in seed] for seed in source['basis']]
        index6={column:i for i,column in enumerate(columns6)}
        for seed in basis:
            dense={index6[tuple(r),tuple(a)]:value for r,a,value in seed}
            if any(sum(coefficient*dense.get(col,0) for col,coefficient in row.items())
                   for row in rows6.values()):
                raise AssertionError(('seed residual',label))
        out=BASE/f'theta8_highest_k6_{label}.json'
        report={'schema':'direct-splitting-fourform330-320-theta8-k6-highest-swap-v1',
                'passed':True,'radical_degree':6,'external_type':label,
                'weight_columns':len(columns6),'raising_rows':len(rows6),
                'rank':source['rank'],'multiplicity':len(basis),'basis':basis,
                'all_signed_raising_rows_swapped':True,
                'all_exact_seed_residuals_zero':True,
                'source_k2_sha256':sha(old),
                'boundary':'Exact abstract factor swap only. Physical theta-eight '
                           'transport, j5 correction image and full symbol '
                           'remain separate.'}
        out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
        summary[label]={'highest_sha256':sha(out),'multiplicity':len(basis),
                        'weight_columns':len(columns6),'raising_rows':len(rows6)}
        print(json.dumps({'label':label,**summary[label]}),flush=True)
    out=BASE/'theta8_k2_k6_swap.json'
    report={'schema':'direct-splitting-fourform330-320-theta8-k2-k6-swap-v1',
            'passed':True,'types':summary,
            'boundary':'Abstract Spin9 highest-source swap for all 32 k6 '
                       'channels. It does not identify physical P320 images.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out)}))


if __name__=='__main__':main()
