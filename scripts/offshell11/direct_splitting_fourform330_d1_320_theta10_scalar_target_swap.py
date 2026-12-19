#!/usr/bin/env python3
"""Exact factor-swapped scalar-target highest bases in radical grades 5 to 8."""
import argparse
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_d1_320_theta10_scalar_target_all import rows_for

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
CHAR=BASE/'theta10_leading_scalar_target_character.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('j',type=int,choices=(5,6,7,8))
    args=parser.parse_args()
    prior=8-args.j
    source=BASE/f'theta10_scalar_target_highest_j{prior}.json'
    data=json.loads(source.read_text());assert data['passed']
    expected=json.loads(CHAR.read_text())['by_radical_degree'][args.j]['scalar_multiplicity']
    assert len(data['basis'])==expected
    columns,rows=rows_for(args.j)
    lookup={key:i for i,key in enumerate(columns)}
    basis=[];supports=[]
    for seed in data['basis']:
        vector=[0]*len(columns)
        for radical,active,coefficient in seed:
            index=lookup[tuple(active),tuple(radical)]
            vector[index]=coefficient
        assert all(sum(value*vector[column] for column,value in row.items())==0
                   for row in rows.values())
        supports.append(sum(bool(x) for x in vector))
        basis.append([[[*key[0]],[*key[1]],value]
                      for key,value in zip(columns,vector) if value])
    report={'schema':'direct-splitting-fourform330-theta10-scalar-target-swap-v1',
            'passed':True,'radical_degree':args.j,'factor_swap_source':prior,
            'factor_swap_wedge_sign':(-1)**(args.j*(8-args.j)),
            'weight_columns':len(columns),'raising_rows':len(rows),
            'invariant_dimension':expected,'basis':basis,'basis_supports':supports,
            'all_raising_residuals_zero':True,
            'bindings':{str(p.relative_to(ROOT)):sha(p) for p in (source,CHAR)},
            'proof':'The exact factor swap is a tensor-factor module isomorphism. Swapped bases satisfy every raising row; source completeness and character give target completeness.',
            'boundary':'Abstract scalar target only. Physical coordinate injection and complete L330 map remain separate.'}
    out=BASE/f'theta10_scalar_target_highest_j{args.j}.json'
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'dimension':expected,'supports':supports}),flush=True)


if __name__=='__main__':main()
