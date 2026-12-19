#!/usr/bin/env python3
"""Whole grade-six second-order gate on the full first-lift family."""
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
from direct_splitting_fourform330_theta12_j2_first_lift_j4_exact_v1 import modular_pivot_rows
from direct_splitting_fourform330_theta12_j3_full_first_lift_j5_mod_v1 import OFFSETS6_CORRECTION
from direct_splitting_fourform330_theta12_j4_full_first_lift_j6_mod_v1 import CORRECTION7

OUT=BASE/'theta12_j8_second_j6_full_gate_mod_v1.json'
BRANCHES=('36','84p','84n','126')


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def assemble():
    first,scalar,paths=assemble_j13()
    assert len(first)==6100 and len(first[0])==2647
    selected=modular_pivot_rows(first,65521)
    assert len(selected)==2566
    rows=[first[i]+[Fraction(0)]*281 for i in selected]
    second=[[Fraction(0)]*2928 for _ in range(660)]
    for branch in BRANCHES:
        for target,start,count in (('16',0,136),('128',272,194)):
            d1_path=BASE/f'theta14_momentum_k6_{branch}_j6_{target}_second_v1.json'
            d1=json.loads(d1_path.read_text());paths.append(d1_path)
            assert d1['passed'] and d1['target_rows_complex']==count
            c1=1024+OFFSETS6_CORRECTION[branch]
            for copy,column in enumerate(d1['projected_d1_values_rational_pairs']):
                for i,(re,im) in enumerate(column):
                    second[start+2*i][c1+copy]=Fraction(*re)
                    second[start+2*i+1][c1+copy]=Fraction(*im)
            version=2 if branch=='126' else 1
            d0_path=BASE/f'theta16_correction_k7_{branch}_j6_{target}_hodge_v{version}.json'
            d0=json.loads(d0_path.read_text());paths.append(d0_path)
            assert d0['passed'] and d0['target_rows_complex']==count
            c2=2647+CORRECTION7[branch]
            for copy,column in enumerate(d0['projected_d0_values_rational_pairs']):
                for i,(re,im) in enumerate(column):
                    second[start+2*i][c2+copy]=Fraction(*re)
                    second[start+2*i+1][c2+copy]=Fraction(*im)
    rows.extend(second)
    scalar=[scalar[0]+[Fraction(0)]*281,scalar[1]+[Fraction(0)]*281]
    assert len(rows)==3226 and all(len(row)==2928 for row in rows)
    return rows,scalar,selected,paths


def main():
    rows,scalar,selected,paths=assemble()
    results=[]
    for prime in (65519,65521):
        first_rank=rank_mod(rows[:2566],prime)
        assert first_rank==2566
        full_rank=rank_mod(rows,prime)
        scalar_rank=rank_mod([*rows,scalar[0]],prime)
        results.append({'prime':prime,'first_lift_rank':first_rank,
                        'full_grade_six_second_order_rank':full_rank,
                        'scalar_augmented_rank':scalar_rank,
                        'scalar_rank_on_joint_kernel':scalar_rank-full_rank})
        print('prime',prime,results[-1],flush=True)
    report={'schema':'direct-splitting-fourform330-theta12-j8-second-j6-full-gate-mod-v1',
            'passed':True,'first_lift_rows_all':6100,
            'selected_first_lift_rows':len(selected),'second_order_real_rows':660,
            'source_first_and_second_correction_columns':2928,
            'selected_first_lift_row_ids':selected,'two_prime_results':results,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in set([*paths,Path(__file__)])},
            'boundary':'Modular complete grade-six second-order necessary gate for the regular strict parent at fixed null momentum. Characteristic-zero certificate or witness, other second-order grades, physical quotient and off-shell closure remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'results':results}),flush=True)


if __name__=='__main__':main()
