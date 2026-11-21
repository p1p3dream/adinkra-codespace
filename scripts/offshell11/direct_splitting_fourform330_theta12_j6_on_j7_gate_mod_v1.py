#!/usr/bin/env python3
"""Two-prime grade-six scalar test on the completed target-grade-seven gate."""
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
    OFFSETS6_SOURCE,SOURCE7)
from direct_splitting_fourform330_theta12_j5_j7_symbol_prefix_mod_v1 import SOURCE8
from direct_splitting_fourform330_theta12_whole_low_gate_mod_v1 import rank_mod

OUT=BASE/'theta12_j6_on_j7_gate_mod_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def assemble_j6_scalar():
    rows,_,paths=assemble_j7()
    scalar=[[Fraction(0)]*2133 for _ in range(4)]
    for k in (6,7,8):
        for _,branch in BRANCHES:
            start={6:823+OFFSETS6_SOURCE[branch],
                   7:1282+SOURCE7[branch],
                   8:1746+SOURCE8[branch]}[k]
            path=BASE/f'theta12_j6_scalar_source_k{k}_{branch}_v1.json'
            data=json.loads(path.read_text());paths.append(path)
            assert data['passed'] and data['target_radical_degree']==6
            for copy,values in enumerate(data['scalar_pivot_values_rational_pairs']):
                assert len(values)==2
                for i,(re,im) in enumerate(values):
                    scalar[2*i][start+copy]=Fraction(*re)
                    scalar[2*i+1][start+copy]=Fraction(*im)
    return rows,scalar,paths


def main():
    rows,scalar,paths=assemble_j6_scalar()
    assert len(rows)==4516 and all(len(row)==2133 for row in rows)
    results=[]
    for prime in (65519,65521):
        rank=rank_mod(rows,prime)
        augmented=rank_mod([*rows,*scalar],prime)
        results.append({'prime':prime,'gate_rank':rank,
                        'scalar_augmented_rank':augmented,
                        'scalar_rank_on_gate_kernel':augmented-rank})
    report={'schema':'direct-splitting-fourform330-theta12-j6-on-j7-gate-mod-v1',
            'passed':True,'joint_columns':2133,'gate_rows':4516,
            'scalar_real_coordinate_rows':4,'two_prime_results':results,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in set(paths)},
            'boundary':'Modular necessary-gate test through target grade seven. A positive result is not a first-lift solution; a zero result requires exact identities. Target grade eight and grade-nine source/correction channels are not included.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'results':results}))


if __name__=='__main__':main()
