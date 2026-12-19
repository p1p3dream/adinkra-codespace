#!/usr/bin/env python3
"""Two-prime grade-five scalar test after the complete target-grade-seven symbol."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j5_on_j6_gate_mod_v1 import (
    assemble_j5,BASE,BRANCHES,SOURCE7)
from direct_splitting_fourform330_theta12_whole_low_gate_mod_v1 import rank_mod

OUT=BASE/'theta12_j5_j7_symbol_prefix_mod_v1.json'
SOURCE8={'36':0,'84p':22,'84n':54,'126':86}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def assemble_symbol_prefix():
    old,scalar,paths=assemble_j5()
    rows=[row+[Fraction(0)]*129 for row in old]
    symbol=[[Fraction(0)]*1875 for _ in range(356)]
    for target,start,count in (('16',0,72),('128',144,106)):
        for _,branch in BRANCHES:
            for k,colstart in ((7,1282+SOURCE7[branch]),
                               (8,1746+SOURCE8[branch])):
                path=BASE/f'theta12_symbol_k{k}_{branch}_j7_{target}_compact_v1.json'
                data=json.loads(path.read_text());paths.append(path)
                assert data['passed'] and data['target_rows']==count
                for copy,values in enumerate(data['projected_values_rational_pairs']):
                    for i,(re,im) in enumerate(values):
                        symbol[start+2*i][colstart+copy]=Fraction(*re)
                        symbol[start+2*i+1][colstart+copy]=Fraction(*im)
    rows.extend(symbol)
    scalar=[row+[Fraction(0)]*129 for row in scalar]
    assert len(rows)==3856 and all(len(row)==1875 for row in rows)
    return rows,scalar,paths


def main():
    rows,scalar,paths=assemble_symbol_prefix()
    result=[]
    for prime in (65519,65521):
        rank=rank_mod(rows,prime)
        augmented=rank_mod([*rows,*scalar],prime)
        result.append({'prime':prime,'gate_rank':rank,
                       'scalar_augmented_rank':augmented,
                       'scalar_rank_on_gate_kernel':augmented-rank})
    report={'schema':'direct-splitting-fourform330-theta12-j5-j7-symbol-prefix-mod-v1',
            'passed':True,'gate_rows':3856,'joint_columns':1875,
            'new_symbol_real_rows':356,'new_leading_source_columns':129,
            'two_prime_results':result,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in set(paths)},
            'boundary':'Modular necessary gate with complete j7 symbol, but no target-j7 first-lift rows or grade-eight corrections. Exact certification remains separate.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'results':result}))


if __name__=='__main__':main()
