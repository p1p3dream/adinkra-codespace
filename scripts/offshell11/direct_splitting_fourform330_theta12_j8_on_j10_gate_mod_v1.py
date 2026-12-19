#!/usr/bin/env python3
"""Test the grade-eight scalar against the complete grade-ten first-lift gate."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j9_full_first_lift_j10_mod_v1 import (
    assemble_j10,BASE,OUT as GATE,BRANCHES)
from direct_splitting_fourform330_theta12_whole_low_gate_mod_v1 import rank_mod

OUT=BASE/'theta12_j8_on_j10_gate_mod_v1.json'
SOURCE8={'36':0,'84p':50,'84n':119,'126':188}
SOURCE9={'36':0,'84p':15,'84n':35,'126':55}
SOURCE10={'36':0,'84p':5,'84n':13,'126':21}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    rows,_,paths=assemble_j10()
    gate=json.loads(GATE.read_text())
    assert gate['passed'] and all(x['gate_rank']==2531
                                  for x in gate['two_prime_results'])
    scalar=[[Fraction(0)]*2610 for _ in range(2)]
    for k,source in ((8,SOURCE8),(9,SOURCE9),(10,SOURCE10)):
        for _,branch in BRANCHES:
            colstart={8:1746,9:2133,10:2394}[k]+source[branch]
            path=BASE/f'theta12_j8_scalar_source_k{k}_{branch}_v1.json'
            data=json.loads(path.read_text());paths.append(path)
            assert data['passed'] and data['target_radical_degree']==8
            for copy,(re,im) in enumerate(data['scalar_pivot_values_rational_pairs']):
                scalar[0][colstart+copy]=Fraction(*re)
                scalar[1][colstart+copy]=Fraction(*im)
    assert any(scalar[0]) and not any(scalar[1])
    results=[]
    for prime in (65519,65521):
        augmented=rank_mod([*rows,*scalar],prime)
        results.append({'prime':prime,'gate_rank':2531,
                        'scalar_augmented_rank':augmented,
                        'scalar_rank_on_gate_kernel':augmented-2531})
    report={'schema':'direct-splitting-fourform330-theta12-j8-on-j10-gate-mod-v1',
            'passed':True,'joint_rows':5988,'joint_columns':2610,
            'two_prime_results':results,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in set([*paths,GATE,Path(__file__)])},
            'boundary':'Modular necessary gate for the grade-eight scalar through target-grade-ten first lift. Exact certificate or witness and independent replay remain required.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'results':results}),flush=True)


if __name__=='__main__':main()
