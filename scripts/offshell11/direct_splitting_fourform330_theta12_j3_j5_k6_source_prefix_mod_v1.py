#!/usr/bin/env python3
"""Modular j3 scalar test including all grade-six leading source columns."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j3_j5_both_partial_mod_v1 import (
    assemble_joint,BASE)
from direct_splitting_fourform330_theta12_j3_full_first_lift_j5_mod_v1 import (
    BRANCHES,OFFSETS6_SOURCE)
from direct_splitting_fourform330_theta12_whole_low_gate_mod_v1 import rank_mod

OUT=BASE/'theta12_j3_j5_k6_source_prefix_mod_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def assemble_prefix():
    rows,scalar,paths=assemble_joint()
    assert len(rows)==2388
    rows=[row+[Fraction(0)]*201 for row in rows]
    for target_type,start,count in (('16',748,96),('128',940,130)):
        for _,branch in BRANCHES:
            path=BASE/f'theta12_adjoint_k6_{branch}_j5_{target_type}.json'
            data=json.loads(path.read_text());paths.append(path)
            assert data['passed']
            for copy,values in enumerate(data['projected_d0_values_rational_pairs']):
                col=823+OFFSETS6_SOURCE[branch]+copy
                assert len(values)==count
                for i,(re,im) in enumerate(values):
                    rows[start+2*i][col]=Fraction(*re)
                    rows[start+2*i+1][col]=Fraction(*im)
    scalar=[row+[Fraction(0)]*201 for row in scalar]
    return rows,scalar,paths


def main():
    rows,scalar,paths=assemble_prefix()
    result=[]
    for prime in (65519,65521):
        base=rank_mod(rows,prime)
        first=rank_mod([*rows,scalar[0]],prime)
        both=rank_mod([*rows,*scalar],prime)
        result.append({'prime':prime,'gate_rank':base,
                       'first_scalar_rank':first,'both_scalar_rank':both})
    report={'schema':'direct-splitting-fourform330-theta12-j3-j5-k6-source-prefix-mod-v1',
            'passed':True,'source_columns':633,'correction_columns':391,
            'symbol_real_rows':1200,'first_lift_real_rows':1188,
            'two_prime_results':result,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in set(paths)},
            'boundary':'Modular necessary gate through target j5 before grade-six correction columns. Scalar ranks are not rational certificates.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),'results':result}))


if __name__=='__main__':main()
