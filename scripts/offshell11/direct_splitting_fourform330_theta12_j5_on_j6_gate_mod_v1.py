#!/usr/bin/env python3
"""Two-prime grade-five scalar test on the completed target-grade-six gate."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j4_full_first_lift_j6_mod_v1 import (
    assemble_j6,BASE,BRANCHES,OFFSETS6_SOURCE,SOURCE7)
from direct_splitting_fourform330_theta12_whole_low_gate_mod_v1 import rank_mod

OUT=BASE/'theta12_j5_on_j6_gate_mod_v1.json'
OFFSETS5={'36':0,'84p':34,'84n':81,'126':128}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def assemble_j5():
    rows,_,paths=assemble_j6()
    assert len(rows)==3500 and all(len(row)==1746 for row in rows)
    scalar=[[Fraction(0)]*1746 for _ in range(10)]
    for k in (5,6,7):
        for _,branch in BRANCHES:
            start={5:457+OFFSETS5[branch],
                   6:823+OFFSETS6_SOURCE[branch],
                   7:1282+SOURCE7[branch]}[k]
            path=BASE/f'theta12_j5_scalar_source_k{k}_{branch}_v1.json'
            data=json.loads(path.read_text());paths.append(path)
            assert data['passed'] and data['target_radical_degree']==5
            for copy,values in enumerate(data['scalar_pivot_values_rational_pairs']):
                assert len(values)==5
                for i,(re,im) in enumerate(values):
                    scalar[2*i][start+copy]=Fraction(*re)
                    scalar[2*i+1][start+copy]=Fraction(*im)
    return rows,scalar,paths


def main():
    rows,scalar,paths=assemble_j5()
    result=[]
    for prime in (65519,65521):
        rank=rank_mod(rows,prime)
        augmented=rank_mod([*rows,*scalar],prime)
        result.append({'prime':prime,'gate_rank':rank,
                       'scalar_augmented_rank':augmented,
                       'scalar_rank_on_gate_kernel':augmented-rank})
    report={'schema':'direct-splitting-fourform330-theta12-j5-on-j6-gate-mod-v1',
            'passed':True,'gate_rows':3500,'joint_columns':1746,
            'scalar_real_coordinate_rows':10,'two_prime_results':result,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in set(paths)},
            'boundary':'Modular necessary gate through target radical grade six. If scalar survives, target grade seven and correction grade eight remain; if not, exact rational identities and independent replay are required.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'results':result}))


if __name__=='__main__':main()
