#!/usr/bin/env python3
"""Two-prime grade-nine scalar test through the complete grade-ten symbol."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j8_full_first_lift_j9_mod_v1 import (
    assemble_j9,BASE,BRANCHES)
from direct_splitting_fourform330_theta12_whole_low_gate_mod_v1 import rank_mod

OUT=BASE/'theta12_j9_j10_symbol_prefix_mod_v1.json'
SOURCE9={'36':0,'84p':15,'84n':35,'126':55}
SOURCE10={'36':0,'84p':5,'84n':13,'126':21}
SOURCE11={'36':0,'84p':2,'84n':4,'126':6}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def assemble_j10_symbol():
    old,_,paths=assemble_j9()
    rows=[row+[Fraction(0)]*9 for row in old]
    symbol=[[Fraction(0)]*2553 for _ in range(36)]
    for target,start,count in (('16',0,8),('128',16,10)):
        for _,branch in BRANCHES:
            for k,colstart in ((10,2394+SOURCE10[branch]),
                               (11,2544+SOURCE11[branch])):
                path=BASE/f'theta12_symbol_k{k}_{branch}_j10_{target}_compact_v1.json'
                data=json.loads(path.read_text());paths.append(path)
                assert data['passed'] and data['target_rows']==count
                for copy,values in enumerate(data['projected_values_rational_pairs']):
                    for i,(re,im) in enumerate(values):
                        symbol[start+2*i][colstart+copy]=Fraction(*re)
                        symbol[start+2*i+1][colstart+copy]=Fraction(*im)
    rows.extend(symbol)
    scalar=[[Fraction(0)]*2553 for _ in range(2)]
    for k,source in ((9,SOURCE9),(10,SOURCE10),(11,SOURCE11)):
        for _,branch in BRANCHES:
            colstart={9:2133,10:2394,11:2544}[k]+source[branch]
            path=BASE/f'theta12_j9_scalar_source_k{k}_{branch}_v1.json'
            data=json.loads(path.read_text());paths.append(path)
            assert data['passed'] and data['target_radical_degree']==9
            for copy,(re,im) in enumerate(data['scalar_pivot_values_rational_pairs']):
                scalar[0][colstart+copy]=Fraction(*re)
                scalar[1][colstart+copy]=Fraction(*im)
    assert len(rows)==5788 and all(len(row)==2553 for row in rows)
    assert any(scalar[0])
    return rows,scalar,paths


def main():
    rows,scalar,paths=assemble_j10_symbol()
    results=[]
    for prime in (65519,65521):
        rank=rank_mod(rows,prime)
        augmented=rank_mod([*rows,*scalar],prime)
        results.append({'prime':prime,'gate_rank':rank,
                        'scalar_augmented_rank':augmented,
                        'scalar_rank_on_gate_kernel':augmented-rank})
    report={'schema':'direct-splitting-fourform330-theta12-j9-j10-symbol-prefix-mod-v1',
            'passed':True,'joint_rows':5788,'joint_columns':2553,
            'scalar_rows':2,'two_prime_results':results,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in set(paths)},
            'boundary':'Modular necessary gate through target-grade-ten symbol only. Grade-ten first lift, exact certificate and independent replay remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'results':results}),flush=True)


if __name__=='__main__':main()
