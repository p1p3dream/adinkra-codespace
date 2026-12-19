#!/usr/bin/env python3
"""Two-prime grade-eight scalar gate through target-grade-nine first lift."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j8_j9_symbol_prefix_mod_v1 import (
    assemble_j9_symbol,BASE,BRANCHES,SOURCE9)
from direct_splitting_fourform330_theta12_whole_low_gate_mod_v1 import rank_mod

OUT=BASE/'theta12_j8_full_first_lift_j9_mod_v1.json'
CORRECTION9={'36':0,'84p':34,'84n':81,'126':128}
CORRECTION10={'36':0,'84p':24,'84n':56,'126':88}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def assemble_j9():
    old,scalar,paths=assemble_j9_symbol()
    rows=[row+[Fraction(0)]*118 for row in old]
    lift=[[Fraction(0)]*2544 for _ in range(356)]
    for target,start,count in (('16',0,72),('128',144,106)):
        for _,branch in BRANCHES:
            for mode,k,colstart in (
                    ('momentum',9,2133+SOURCE9[branch]),
                    ('correction',9,2211+CORRECTION9[branch]),
                    ('correction',10,2426+CORRECTION10[branch])):
                degree=12 if mode=='momentum' else 14
                path=BASE/f'theta{degree}_{mode}_k{k}_{branch}_j9_{target}_compact_v1.json'
                data=json.loads(path.read_text());paths.append(path)
                assert data['passed'] and data['target_rows']==count
                for copy,values in enumerate(data['projected_values_rational_pairs']):
                    for i,(re,im) in enumerate(values):
                        lift[start+2*i][colstart+copy]=Fraction(*re)
                        lift[start+2*i+1][colstart+copy]=Fraction(*im)
    rows.extend(lift)
    scalar=[row+[Fraction(0)]*118 for row in scalar]
    assert len(rows)==5752 and all(len(row)==2544 for row in rows)
    return rows,scalar,paths


def main():
    rows,scalar,paths=assemble_j9()
    results=[]
    for prime in (65519,65521):
        rank=rank_mod(rows,prime)
        augmented=rank_mod([*rows,*scalar],prime)
        results.append({'prime':prime,'gate_rank':rank,
                        'scalar_augmented_rank':augmented,
                        'scalar_rank_on_gate_kernel':augmented-rank})
    report={'schema':'direct-splitting-fourform330-theta12-j8-full-first-lift-j9-mod-v1',
            'passed':True,'leading_source_columns':1055,'correction_columns':1489,
            'symbol_real_rows':2360,'first_lift_real_rows':3392,
            'two_prime_results':results,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in set(paths)},
            'boundary':'Modular necessary first-lift gate through target grade nine. Exact identities or witnesses, independent replay and physical controls are required for a characteristic-zero conclusion.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'results':results}),flush=True)


if __name__=='__main__':main()
