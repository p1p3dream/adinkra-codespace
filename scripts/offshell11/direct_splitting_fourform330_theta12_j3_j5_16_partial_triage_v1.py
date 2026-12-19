#!/usr/bin/env python3
"""Monotone scalar survival test on target j5 type16 before k6 corrections."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j3_full_p0_low_lift_mod_v1 import (
    assemble_gate,BASE,BRANCHES,OFFSETS)
from direct_splitting_fourform330_theta12_whole_low_gate_mod_v1 import rank_mod

OUT=BASE/'theta12_j3_j5_16_partial_triage_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def assemble_partial():
    rows,scalar,paths=assemble_gate()
    target=[[Fraction(0)]*823 for _ in range(208)]
    for _,branch in BRANCHES:
        for mode,start in (('momentum',457),('correction',640)):
            degree=12 if mode=='momentum' else 14
            path=BASE/f'theta{degree}_{mode}_k5_{branch}_j5_16_compact_v1.json'
            data=json.loads(path.read_text());paths.append(path)
            assert data['passed'] and data['target_rows']==104
            for copy,values in enumerate(data['projected_values_rational_pairs']):
                col=start+OFFSETS[branch]+copy
                for i,(re,im) in enumerate(values):
                    target[2*i][col]=Fraction(*re)
                    target[2*i+1][col]=Fraction(*im)
    rows.extend(target)
    return rows,scalar,paths


def main():
    rows,scalar,paths=assemble_partial()
    results=[]
    for prime in (65519,65521):
        base=rank_mod(rows,prime)
        first=rank_mod([*rows,scalar[0]],prime)
        both=rank_mod([*rows,*scalar],prime)
        results.append({'prime':prime,'partial_gate_rank':base,
                        'first_scalar_rank':first,'both_scalar_rank':both})
    report={'schema':'direct-splitting-fourform330-theta12-j3-j5-16-partial-triage-v1',
            'passed':True,'source_columns':432,'correction_columns_through_k5':391,
            'symbol_rows':1200,'first_lift_rows_through_j4':660,
            'target_j5_type16_real_rows':208,'two_prime_results':results,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in set(paths)},
            'boundary':'Modular partial gate before k6 corrections and target type128. Scalar survival is monotone under adding correction columns, but added target rows may still obstruct. No full first-lift theorem.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),'results':results}))


if __name__=='__main__':main()
