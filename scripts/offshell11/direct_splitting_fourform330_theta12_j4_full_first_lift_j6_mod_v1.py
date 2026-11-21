#!/usr/bin/env python3
"""Two-prime j4 scalar necessary first-lift gate through target grade six."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j4_on_j5_gate_mod_v1 import (
    assemble_scalar,BASE,BRANCHES,OFFSETS6_SOURCE)
from direct_splitting_fourform330_theta12_j3_full_first_lift_j5_mod_v1 import (
    OFFSETS6_CORRECTION)
from direct_splitting_fourform330_theta12_whole_low_gate_mod_v1 import rank_mod

OUT=BASE/'theta12_j4_full_first_lift_j6_mod_v1.json'
SOURCE7={'36':0,'84p':34,'84n':81,'126':128}
CORRECTION7={'36':0,'84p':51,'84n':124,'126':197}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def assemble_j6():
    old,scalar,paths=assemble_scalar()
    rows=[row+[Fraction(0)]*464 for row in old]
    symbol=[[Fraction(0)]*1746 for _ in range(452)]
    lift=[[Fraction(0)]*1746 for _ in range(660)]
    for target,symbol_start,symbol_count,lift_start,lift_count in (
            ('16',0,96,0,136),('128',192,130,272,194)):
        for _,branch in BRANCHES:
            for k,colstart in ((6,823+OFFSETS6_SOURCE[branch]),
                               (7,1282+SOURCE7[branch])):
                path=BASE/f'theta12_symbol_k{k}_{branch}_j6_{target}_compact_v1.json'
                data=json.loads(path.read_text());paths.append(path)
                assert data['passed'] and data['target_rows']==symbol_count
                for copy,values in enumerate(data['projected_values_rational_pairs']):
                    for i,(re,im) in enumerate(values):
                        symbol[symbol_start+2*i][colstart+copy]=Fraction(*re)
                        symbol[symbol_start+2*i+1][colstart+copy]=Fraction(*im)
            for mode,k,colstart in (
                    ('momentum',6,823+OFFSETS6_SOURCE[branch]),
                    ('correction',6,1024+OFFSETS6_CORRECTION[branch]),
                    ('correction',7,1465+CORRECTION7[branch])):
                degree=12 if mode=='momentum' else 14
                path=BASE/f'theta{degree}_{mode}_k{k}_{branch}_j6_{target}_compact_v1.json'
                data=json.loads(path.read_text());paths.append(path)
                assert data['passed'] and data['target_rows']==lift_count
                for copy,values in enumerate(data['projected_values_rational_pairs']):
                    for i,(re,im) in enumerate(values):
                        lift[lift_start+2*i][colstart+copy]=Fraction(*re)
                        lift[lift_start+2*i+1][colstart+copy]=Fraction(*im)
    rows.extend(symbol);rows.extend(lift)
    scalar=[row+[Fraction(0)]*464 for row in scalar]
    assert len(rows)==3500 and all(len(row)==1746 for row in rows)
    return rows,scalar,paths


def main():
    rows,scalar,paths=assemble_j6()
    result=[]
    for prime in (65519,65521):
        rank=rank_mod(rows,prime)
        augmented=rank_mod([*rows,*scalar],prime)
        result.append({'prime':prime,'gate_rank':rank,
                       'scalar_augmented_rank':augmented,
                       'scalar_rank_on_gate_kernel':augmented-rank})
    report={'schema':'direct-splitting-fourform330-theta12-j4-full-first-lift-j6-mod-v1',
            'passed':True,'source_columns':816,'correction_columns':930,
            'symbol_real_rows':1652,'first_lift_real_rows':1848,
            'two_prime_results':result,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in set(paths)},
            'boundary':'Modular necessary gate through target j6. Exact identities or witnesses and independent physical checks are required before a characteristic-zero conclusion.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'results':result}))


if __name__=='__main__':main()
