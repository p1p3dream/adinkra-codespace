#!/usr/bin/env python3
"""Two-prime joint j5 target triage before grade-six correction columns."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j3_j5_16_partial_triage_v1 import (
    assemble_partial,BASE,BRANCHES,OFFSETS)
from direct_splitting_fourform330_theta12_whole_low_gate_mod_v1 import rank_mod

OUT=BASE/'theta12_j3_j5_both_partial_mod_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def assemble_joint():
    rows,scalar,paths=assemble_partial()
    type128=[[Fraction(0)]*823 for _ in range(320)]
    for _,branch in BRANCHES:
        for mode,start in (('momentum',457),('correction',640)):
            degree=12 if mode=='momentum' else 14
            path=BASE/f'theta{degree}_{mode}_k5_{branch}_j5_128_compact_v1.json'
            data=json.loads(path.read_text());paths.append(path)
            assert data['passed'] and data['target_rows']==160
            for copy,values in enumerate(data['projected_values_rational_pairs']):
                col=start+OFFSETS[branch]+copy
                for i,(re,im) in enumerate(values):
                    type128[2*i][col]=Fraction(*re)
                    type128[2*i+1][col]=Fraction(*im)
    rows.extend(type128)
    return rows,scalar,paths


def main():
    rows,scalar,paths=assemble_joint()
    result=[]
    for prime in (65519,65521):
        base=rank_mod(rows,prime)
        first=rank_mod([*rows,scalar[0]],prime)
        both=rank_mod([*rows,*scalar],prime)
        result.append({'prime':prime,'joint_rank_before_k6':base,
                       'first_scalar_rank':first,'both_scalar_rank':both})
    report={'schema':'direct-splitting-fourform330-theta12-j3-j5-both-partial-mod-v1',
            'passed':True,'columns_before_k6':823,'symbol_real_rows':1200,
            'first_lift_real_rows_through_j5':1188,'two_prime_results':result,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in set(paths)},
            'boundary':'Necessary modular gate before the full grade-six correction family. No rational full first-lift verdict.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),'results':result}))


if __name__=='__main__':main()
