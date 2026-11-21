#!/usr/bin/env python3
"""Test j4 scalar visibility on the completed theta12 j5 first-lift gate."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j3_full_first_lift_j5_mod_v1 import (
    assemble_full,BASE,BRANCHES,OFFSETS,OFFSETS6_SOURCE)
from direct_splitting_fourform330_theta12_whole_low_gate_mod_v1 import rank_mod

OUT=BASE/'theta12_j4_on_j5_gate_mod_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def assemble_scalar():
    rows,_,paths=assemble_full()
    scalar=[[Fraction(0)]*1282 for _ in range(4)]
    old=json.loads((BASE/'theta12_j0123_42term_joint_36_84p_84n_126.json').read_text())
    source={tuple(label):i for i,label in enumerate(old['source_labels'])}
    assert len(source)==249
    for k in (4,5,6):
        for typ,branch in BRANCHES:
            path=BASE/f'theta12_j4_scalar_source_k{k}_{branch}_v1.json'
            data=json.loads(path.read_text());paths.append(path)
            assert data['passed'] and data['target_radical_degree']==4
            for copy,values in enumerate(data['scalar_pivot_values_rational_pairs']):
                if k==4:col=source[k,typ,branch,copy]
                elif k==5:col=457+OFFSETS[branch]+copy
                else:col=823+OFFSETS6_SOURCE[branch]+copy
                assert len(values)==2
                for i,(re,im) in enumerate(values):
                    scalar[2*i][col]=Fraction(*re)
                    scalar[2*i+1][col]=Fraction(*im)
    return rows,scalar,paths


def main():
    rows,scalar,paths=assemble_scalar()
    results=[]
    for prime in (65519,65521):
        rank=rank_mod(rows,prime)
        augmented=rank_mod([*rows,*scalar],prime)
        results.append({'prime':prime,'gate_rank':rank,
                        'scalar_augmented_rank':augmented,
                        'scalar_rank_on_gate_kernel':augmented-rank})
    report={'schema':'direct-splitting-fourform330-theta12-j4-on-j5-gate-mod-v1',
            'passed':True,'gate_columns':1282,'gate_rows':2388,
            'scalar_real_rows':4,'two_prime_results':results,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in set(paths)},
            'boundary':'Modular necessary-gate test of the two complex detecting j4 scalar pivots. Characteristic-zero identity or survivor and higher target grades remain separate.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'results':results}))


if __name__=='__main__':main()
