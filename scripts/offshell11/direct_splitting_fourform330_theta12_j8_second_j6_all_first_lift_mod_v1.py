#!/usr/bin/env python3
"""Test the second-order grade-six dual on the entire first-lift kernel."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j8_final_lift_j13_mod_v1 import (
    assemble_j13,BASE)
from direct_splitting_fourform330_theta12_whole_low_gate_mod_v1 import rank_mod
from direct_splitting_fourform330_theta12_j3_full_first_lift_j5_mod_v1 import (
    OFFSETS6_CORRECTION)

OUT=BASE/'theta12_j8_second_j6_all_first_lift_mod_v1.json'
BRANCHES=('36','84p','84n','126')


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def assemble():
    rows,scalar,paths=assemble_j13()
    assert len(rows)==6100 and len(rows[0])==2647
    dual=[Fraction(0)]*2647
    for branch in BRANCHES:
        path=BASE/f'theta12_j8_second_j6_dual_pullback_k6_{branch}_v1.json'
        data=json.loads(path.read_text());assert data['passed'];paths.append(path)
        start=1024+OFFSETS6_CORRECTION[branch]
        for copy,pair in enumerate(data['dual_pulled_source_values']):
            dual[start+copy]=Fraction(*pair)
    assert any(dual)
    return rows,scalar,dual,paths


def main():
    rows,scalar,dual,paths=assemble()
    results=[]
    for prime in (65519,65521):
        gate=rank_mod(rows,prime)
        with_dual=rank_mod([*rows,dual],prime)
        with_scalar=rank_mod([*rows,dual,scalar[0]],prime)
        results.append({'prime':prime,'first_lift_rank':gate,
                        'with_second_order_grade_six_dual':with_dual,
                        'with_grade_eight_scalar':with_scalar,
                        'scalar_rank_on_joint_kernel':with_scalar-with_dual})
        print('prime',prime,results[-1],flush=True)
    report={'schema':'direct-splitting-fourform330-theta12-j8-second-j6-all-first-lift-mod-v1',
            'passed':True,'first_lift_rows':6100,'source_and_first_correction_columns':2647,
            'second_order_dual_rows':1,'two_prime_results':results,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in set([*paths,Path(__file__)])},
            'boundary':'Modular necessary second-order grade-six obstruction on the complete recorded invariant first-lift gate. Exact identity or survivor and independent replay remain required. Other second-order target grades and unrestricted constructions are separate.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'results':results}),flush=True)


if __name__=='__main__':main()
