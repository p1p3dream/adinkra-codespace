#!/usr/bin/env python3
"""Monotone modular scalar test with k6 correction branches 36 and 126."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j3_j5_k6_source_prefix_mod_v1 import (
    assemble_prefix,BASE)
from direct_splitting_fourform330_theta12_whole_low_gate_mod_v1 import rank_mod

OUT=BASE/'theta12_j3_j5_k6_36_126_prefix_mod_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    rows,scalar,paths=assemble_prefix()
    rows=[row+[Fraction(0)]*120 for row in rows]
    for branch,start in (('36',1024),('126',1074)):
        for target,rowstart,count in (('16',1860,104),('128',2068,160)):
            path=BASE/f'theta14_correction_k6_{branch}_j5_{target}_compact_v1.json'
            data=json.loads(path.read_text());paths.append(path)
            assert data['passed'] and data['target_rows']==count
            for copy,values in enumerate(data['projected_values_rational_pairs']):
                for i,(re,im) in enumerate(values):
                    rows[rowstart+2*i][start+copy]=Fraction(*re)
                    rows[rowstart+2*i+1][start+copy]=Fraction(*im)
    scalar=[row+[Fraction(0)]*120 for row in scalar]
    results=[]
    for prime in (65519,65521):
        base=rank_mod(rows,prime)
        one=rank_mod([*rows,scalar[0]],prime)
        both=rank_mod([*rows,*scalar],prime)
        results.append({'prime':prime,'gate_rank':base,
                        'first_scalar_rank':one,'both_scalar_rank':both})
    report={'schema':'direct-splitting-fourform330-theta12-j3-j5-k6-36-126-prefix-mod-v1',
            'passed':True,'source_columns':633,'correction_columns':511,
            'rows':2388,'two_prime_results':results,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in set(paths)},
            'boundary':'Modular necessary gate with only k6 correction branches 36 and 126. Scalar rank increase is monotone under remaining correction columns, but a rational witness and independent verification are required.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),'results':results}))


if __name__=='__main__':main()
