#!/usr/bin/env python3
"""Two-prime grade-eight scalar test through the complete grade-nine symbol."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j7_full_first_lift_j8_mod_v1 import (
    assemble_j8,BASE,BRANCHES)
from direct_splitting_fourform330_theta12_whole_low_gate_mod_v1 import rank_mod

OUT=BASE/'theta12_j8_j9_symbol_prefix_mod_v1.json'
SOURCE8={'36':0,'84p':50,'84n':119,'126':188}
SOURCE9={'36':0,'84p':15,'84n':35,'126':55}
SOURCE10={'36':0,'84p':5,'84n':13,'126':21}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def assemble_j9_symbol():
    old,_,paths=assemble_j8()
    rows=[row+[Fraction(0)]*32 for row in old]
    symbol=[[Fraction(0)]*2426 for _ in range(120)]
    for target,start,count in (('16',0,28),('128',56,32)):
        for _,branch in BRANCHES:
            for k,colstart in ((9,2133+SOURCE9[branch]),
                               (10,2394+SOURCE10[branch])):
                path=BASE/f'theta12_symbol_k{k}_{branch}_j9_{target}_compact_v1.json'
                data=json.loads(path.read_text());paths.append(path)
                assert data['passed'] and data['target_rows']==count
                for copy,values in enumerate(data['projected_values_rational_pairs']):
                    for i,(re,im) in enumerate(values):
                        symbol[start+2*i][colstart+copy]=Fraction(*re)
                        symbol[start+2*i+1][colstart+copy]=Fraction(*im)
    rows.extend(symbol)
    scalar=[[Fraction(0)]*2426 for _ in range(2)]
    for k,source in ((8,SOURCE8),(9,SOURCE9),(10,SOURCE10)):
        for _,branch in BRANCHES:
            colstart={8:1746,9:2133,10:2394}[k]+source[branch]
            path=BASE/f'theta12_j8_scalar_source_k{k}_{branch}_v1.json'
            data=json.loads(path.read_text());paths.append(path)
            assert data['passed'] and data['target_radical_degree']==8
            for copy,(re,im) in enumerate(data['scalar_pivot_values_rational_pairs']):
                scalar[0][colstart+copy]=Fraction(*re)
                scalar[1][colstart+copy]=Fraction(*im)
    assert len(rows)==5396 and all(len(row)==2426 for row in rows)
    assert any(scalar[0])
    return rows,scalar,paths


def main():
    rows,scalar,paths=assemble_j9_symbol()
    results=[]
    for prime in (65519,65521):
        rank=rank_mod(rows,prime)
        augmented=rank_mod([*rows,*scalar],prime)
        results.append({'prime':prime,'gate_rank':rank,
                        'scalar_augmented_rank':augmented,
                        'scalar_rank_on_gate_kernel':augmented-rank})
    report={'schema':'direct-splitting-fourform330-theta12-j8-j9-symbol-prefix-mod-v1',
            'passed':True,'joint_rows':5396,'joint_columns':2426,
            'scalar_rows':2,'two_prime_results':results,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in set(paths)},
            'boundary':'Modular necessary gate through target-grade-nine symbol only. Grade-nine first lift, exact certificate and independent replay remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'results':results}),flush=True)


if __name__=='__main__':main()
