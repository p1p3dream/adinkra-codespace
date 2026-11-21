#!/usr/bin/env python3
"""Two-prime grade-seven scalar test after the complete target-grade-eight symbol."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j5_full_first_lift_j7_mod_v1 import (
    assemble_j7,BASE,BRANCHES)
from direct_splitting_fourform330_theta12_j5_on_j6_gate_mod_v1 import (
    SOURCE7)
from direct_splitting_fourform330_theta12_j5_j7_symbol_prefix_mod_v1 import SOURCE8
from direct_splitting_fourform330_theta12_whole_low_gate_mod_v1 import rank_mod

OUT=BASE/'theta12_j7_j8_symbol_prefix_mod_v1.json'
SOURCE9={'36':0,'84p':15,'84n':35,'126':55}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def assemble_j8_symbol():
    old,_,paths=assemble_j7()
    rows=[row+[Fraction(0)]*78 for row in old]
    symbol=[[Fraction(0)]*2211 for _ in range(232)]
    for target,start,count in (('16',0,48),('128',96,68)):
        for _,branch in BRANCHES:
            for k,colstart in ((8,1746+SOURCE8[branch]),
                               (9,2133+SOURCE9[branch])):
                path=BASE/f'theta12_symbol_k{k}_{branch}_j8_{target}_compact_v1.json'
                data=json.loads(path.read_text());paths.append(path)
                assert data['passed'] and data['target_rows']==count
                for copy,values in enumerate(data['projected_values_rational_pairs']):
                    for i,(re,im) in enumerate(values):
                        symbol[start+2*i][colstart+copy]=Fraction(*re)
                        symbol[start+2*i+1][colstart+copy]=Fraction(*im)
    rows.extend(symbol)
    scalar=[[Fraction(0)]*2211 for _ in range(4)]
    for k in (7,8,9):
        for _,branch in BRANCHES:
            colstart={7:1282+SOURCE7[branch],
                      8:1746+SOURCE8[branch],
                      9:2133+SOURCE9[branch]}[k]
            path=BASE/f'theta12_j7_scalar_source_k{k}_{branch}_v1.json'
            data=json.loads(path.read_text());paths.append(path)
            assert data['passed'] and data['target_radical_degree']==7
            for copy,values in enumerate(data['scalar_pivot_values_rational_pairs']):
                assert len(values)==2
                for i,(re,im) in enumerate(values):
                    scalar[2*i][colstart+copy]=Fraction(*re)
                    scalar[2*i+1][colstart+copy]=Fraction(*im)
    assert len(rows)==4748 and all(len(row)==2211 for row in rows)
    return rows,scalar,paths


def main():
    rows,scalar,paths=assemble_j8_symbol()
    results=[]
    for prime in (65519,65521):
        rank=rank_mod(rows,prime)
        augmented=rank_mod([*rows,*scalar],prime)
        results.append({'prime':prime,'gate_rank':rank,
                        'scalar_augmented_rank':augmented,
                        'scalar_rank_on_gate_kernel':augmented-rank})
    report={'schema':'direct-splitting-fourform330-theta12-j7-j8-symbol-prefix-mod-v1',
            'passed':True,'joint_columns':2211,'gate_rows':4748,
            'new_grade_nine_leading_source_columns':78,
            'new_target_j8_symbol_real_rows':232,
            'two_prime_results':results,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in set(paths)},
            'boundary':'Modular necessary gate with complete target-j8 symbol, but no target-j8 first-lift rows or grade-nine corrections. Exact certification remains separate.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'results':results}))


if __name__=='__main__':main()
