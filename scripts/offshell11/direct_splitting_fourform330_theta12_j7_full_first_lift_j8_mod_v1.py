#!/usr/bin/env python3
"""Two-prime grade-seven scalar gate through the target-grade-eight first lift."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j7_j8_symbol_prefix_mod_v1 import (
    assemble_j8_symbol,BASE,BRANCHES,SOURCE8)
from direct_splitting_fourform330_theta12_whole_low_gate_mod_v1 import rank_mod

OUT=BASE/'theta12_j7_full_first_lift_j8_mod_v1.json'
CORRECTION8={'36':0,'84p':50,'84n':119,'126':188}
CORRECTION9={'36':0,'84p':34,'84n':81,'126':128}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def assemble_j8():
    old,scalar,paths=assemble_j8_symbol()
    rows=[row+[Fraction(0)]*183 for row in old]
    lift=[[Fraction(0)]*2394 for _ in range(528)]
    for target,start,count in (('16',0,104),('128',208,160)):
        for _,branch in BRANCHES:
            for mode,k,colstart in (
                    ('momentum',8,1746+SOURCE8[branch]),
                    ('correction',8,1875+CORRECTION8[branch]),
                    ('correction',9,2211+CORRECTION9[branch])):
                degree=12 if mode=='momentum' else 14
                path=BASE/f'theta{degree}_{mode}_k{k}_{branch}_j8_{target}_compact_v1.json'
                data=json.loads(path.read_text());paths.append(path)
                assert data['passed'] and data['target_rows']==count
                for copy,values in enumerate(data['projected_values_rational_pairs']):
                    for i,(re,im) in enumerate(values):
                        lift[start+2*i][colstart+copy]=Fraction(*re)
                        lift[start+2*i+1][colstart+copy]=Fraction(*im)
    rows.extend(lift)
    scalar=[row+[Fraction(0)]*183 for row in scalar]
    assert len(rows)==5276 and all(len(row)==2394 for row in rows)
    return rows,scalar,paths


def main():
    rows,scalar,paths=assemble_j8()
    results=[]
    for prime in (65519,65521):
        rank=rank_mod(rows,prime)
        augmented=rank_mod([*rows,*scalar],prime)
        results.append({'prime':prime,'gate_rank':rank,
                        'scalar_augmented_rank':augmented,
                        'scalar_rank_on_gate_kernel':augmented-rank})
    report={'schema':'direct-splitting-fourform330-theta12-j7-full-first-lift-j8-mod-v1',
            'passed':True,'leading_source_columns':1023,'correction_columns':1371,
            'symbol_real_rows':2240,'first_lift_real_rows':3036,
            'two_prime_results':results,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in set(paths)},
            'boundary':'Modular necessary first-lift gate through target grade eight. Exact identities or witnesses, independent replay and physical controls are required for a characteristic-zero conclusion.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'results':results}))


if __name__=='__main__':main()
