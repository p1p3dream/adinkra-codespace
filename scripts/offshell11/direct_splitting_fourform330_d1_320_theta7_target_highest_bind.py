#!/usr/bin/env python3
"""Bind all abstract Spin9 target highest bases for the theta-seven W320 image."""
import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
EXPECTED=[(1,1),(2,5),(4,12),(8,17),(8,17),(4,12),(2,5),(1,1)]


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    blocks=[];total=0;bindings={}
    for j,(m16,m128) in enumerate(EXPECTED):
        row={'radical_degree':j}
        for label,expected in (('16',m16),('128',m128)):
            path=BASE/f'theta7_target_highest_j{j}_{label}.json'
            r=json.loads(path.read_text())
            if not r['passed'] or r['radical_degree']!=j or r['target_type']!=label or r['multiplicity']!=expected:
                raise AssertionError(('target block',j,label))
            if r['weight_columns']-r['rank']!=expected:
                raise AssertionError('rank/nullity')
            row[label]={'multiplicity':expected,'weight_columns':r['weight_columns'],
                        'rank':r['rank'],'basis_supports':[len(x) for x in r['basis']]}
            bindings[str(path.relative_to(ROOT))]=sha(path)
        row['W320_singlet_count']=4*m16+2*m128
        total+=row['W320_singlet_count']
        blocks.append(row)
    if total!=260:raise AssertionError('target capacity')
    out=BASE/'theta7_target_highest_bind.json'
    report={'schema':'direct-splitting-fourform330-320-theta7-target-highest-bind-v1',
            'passed':True,'blocks':blocks,'total_W320_singlet_count':total,
            'bindings':bindings,
            'boundary':'Complete abstract exterior-pair 16/128 highest bases '
                       'and character count. Physical W320 embeddings, '
                       'target invariant coevaluations and injective coordinate '
                       'pairing are not yet supplied. Not a full symbol test.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'target_singlets':total,'by_radical_degree':
                      [b['W320_singlet_count'] for b in blocks]}))


if __name__=='__main__':main()
