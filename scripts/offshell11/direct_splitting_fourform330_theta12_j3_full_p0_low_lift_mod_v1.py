#!/usr/bin/env python3
"""Two-prime j3 scalar triage with full k<=5 p0 and first lift through j4."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j2_first_lift_j4_exact_v1 import (
    assemble_exact,BRANCHES,OFFSETS,BASE)
from direct_splitting_fourform330_theta12_whole_low_gate_mod_v1 import rank_mod

OUT=BASE/'theta12_j3_full_p0_low_lift_mod_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def assemble_gate():
    rows,_,paths=assemble_exact()
    symbol_j5=[[Fraction(0)]*823 for _ in range(452)]
    for _,branch in BRANCHES:
        for target_type,start,count in (('16',0,96),('128',192,130)):
            path=BASE/f'theta12_adjoint_k5_{branch}_j5_{target_type}.json'
            data=json.loads(path.read_text());paths.append(path)
            assert data['passed']
            for copy,values in enumerate(data['projected_d0_values_rational_pairs']):
                col=457+OFFSETS[branch]+copy
                assert len(values)==count
                for i,(re,im) in enumerate(values):
                    symbol_j5[start+2*i][col]=Fraction(*re)
                    symbol_j5[start+2*i+1][col]=Fraction(*im)
    scalar=[[Fraction(0)]*823 for _ in range(2)]
    source=[tuple(x) for x in json.loads((BASE/'theta12_j0123_42term_joint_36_84p_84n_126.json').read_text())['source_labels']]
    source += [(5,typ,branch,copy) for typ,branch in BRANCHES
               for copy in range({'36':34,'84':47,'126':55}[typ])]
    index={key:i for i,key in enumerate(source)}
    assert len(index)==432
    for k in (3,4,5):
        for typ,branch in BRANCHES:
            path=BASE/f'theta12_j3_scalar_source_k{k}_{branch}_v1.json'
            data=json.loads(path.read_text());paths.append(path)
            assert data['passed']
            for copy,values in enumerate(data['scalar_pivot_values_rational_pairs']):
                source_col=index[k,typ,branch,copy]
                col=source_col if source_col<249 else 457+source_col-249
                for coordinate,(re,im) in enumerate(values):
                    assert Fraction(*im)==0
                    scalar[coordinate][col]=Fraction(*re)
    ordered=[*rows[:392],*rows[696:1052],*symbol_j5,
             *rows[392:696],*rows[1052:]]
    assert len(ordered)==1860
    return ordered,scalar,paths


def main():
    rows,scalar,paths=assemble_gate()
    result=[]
    for prime in (65519,65521):
        base=rank_mod(rows,prime)
        plus_one=rank_mod([*rows,scalar[0]],prime)
        plus_both=rank_mod([*rows,*scalar],prime)
        result.append({'prime':prime,'gate_rank':base,
                       'first_scalar_rank':plus_one,'both_scalar_rank':plus_both})
    report={'schema':'direct-splitting-fourform330-theta12-j3-full-p0-low-lift-mod-v1',
            'passed':True,'source_columns':432,'correction_columns':391,
            'symbol_real_rows':1200,'first_lift_real_rows':660,
            'two_prime_results':result,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in set([*paths,Path(__file__)])},
            'boundary':'Modular necessary gate only. First-lift j5 and correction k6 are omitted; no rational theorem from modular ranks.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),'results':result}))


if __name__=='__main__':main()
