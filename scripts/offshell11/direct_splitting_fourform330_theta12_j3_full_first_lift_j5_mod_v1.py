#!/usr/bin/env python3
"""Two-prime full j3 scalar first-lift gate through target grade five."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j3_full_p0_low_lift_mod_v1 import (
    assemble_gate,BASE,BRANCHES,OFFSETS)
from direct_splitting_fourform330_theta12_whole_low_gate_mod_v1 import rank_mod

OUT=BASE/'theta12_j3_full_first_lift_j5_mod_v1.json'
OFFSETS6_SOURCE={'36':0,'84p':34,'84n':85,'126':136}
OFFSETS6_CORRECTION={'36':0,'84p':50,'84n':119,'126':188}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def assemble_full():
    low,scalar,paths=assemble_gate()
    rows=[row+[Fraction(0)]*459 for row in low]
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
    lift=[[Fraction(0)]*1282 for _ in range(528)]
    for target_type,start,count in (('16',0,104),('128',208,160)):
        for _,branch in BRANCHES:
            for kind,k,colstart in (('momentum',5,457+OFFSETS[branch]),
                                    ('correction',5,640+OFFSETS[branch]),
                                    ('correction',6,1024+OFFSETS6_CORRECTION[branch])):
                degree=12 if kind=='momentum' else 14
                path=BASE/f'theta{degree}_{kind}_k{k}_{branch}_j5_{target_type}_compact_v1.json'
                data=json.loads(path.read_text());paths.append(path)
                assert data['passed'] and data['target_rows']==count
                for copy,values in enumerate(data['projected_values_rational_pairs']):
                    col=colstart+copy
                    for i,(re,im) in enumerate(values):
                        lift[start+2*i][col]=Fraction(*re)
                        lift[start+2*i+1][col]=Fraction(*im)
    rows+=lift
    scalar=[row+[Fraction(0)]*459 for row in scalar]
    assert len(rows)==2388 and all(len(row)==1282 for row in rows)
    return rows,scalar,paths


def main():
    rows,scalar,paths=assemble_full()
    result=[]
    for prime in (65519,65521):
        base=rank_mod(rows,prime)
        first=rank_mod([*rows,scalar[0]],prime)
        both=rank_mod([*rows,*scalar],prime)
        result.append({'prime':prime,'gate_rank':base,
                       'first_scalar_rank':first,'both_scalar_rank':both})
    report={'schema':'direct-splitting-fourform330-theta12-j3-full-first-lift-j5-mod-v1',
            'passed':True,'source_columns':633,'correction_columns':649,
            'symbol_real_rows':1200,'first_lift_real_rows':1188,
            'two_prime_results':result,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in set(paths)},
            'boundary':'Two-prime triage of the necessary j3 scalar first-lift gate through target j5, including grade-six leading sources. Rational identity or survivor and independent physical checks remain required.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),'results':result}))


if __name__=='__main__':main()
