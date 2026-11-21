#!/usr/bin/env python3
"""Two-prime grade-six second-order membership gate for the scalar witness."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_whole_low_gate_mod_v1 import rank_mod

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta12_j8_second_j6_gate_mod_v1.json'
BRANCHES=('36','84p','84n','126')


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def assemble():
    width=281
    rows=[[Fraction(0)]*width for _ in range(660)]
    defect=[Fraction(0)]*660
    paths=[];col=0
    for target,rowstart,count in (('16',0,136),('128',272,194)):
        path=BASE/f'theta12_j8_second_defect_j6_{target}_v1.json'
        data=json.loads(path.read_text());paths.append(path)
        assert data['passed'] and data['target_rows_complex']==count
        for i,(re,im) in enumerate(data['defect_rational_pairs']):
            defect[rowstart+2*i]=Fraction(*re)
            defect[rowstart+2*i+1]=Fraction(*im)
    for branch in BRANCHES:
        expected={'36':51,'84p':73,'84n':73,'126':84}[branch]
        for target,rowstart,count in (('16',0,136),('128',272,194)):
            version=2 if branch=='126' else 1
            path=BASE/f'theta16_correction_k7_{branch}_j6_{target}_hodge_v{version}.json'
            data=json.loads(path.read_text());paths.append(path)
            assert data['passed'] and data['copies']==expected
            assert data['target_rows_complex']==count
            for copy,column in enumerate(data['projected_d0_values_rational_pairs']):
                for i,(re,im) in enumerate(column):
                    rows[rowstart+2*i][col+copy]=Fraction(*re)
                    rows[rowstart+2*i+1][col+copy]=Fraction(*im)
        col+=expected
    assert col==width
    return rows,defect,paths


def main():
    rows,defect,paths=assemble()
    assert any(defect)
    results=[]
    for prime in (65519,65521):
        rank=rank_mod(rows,prime)
        aug=rank_mod([row+[value] for row,value in zip(rows,defect)],prime)
        results.append({'prime':prime,'correction_rank':rank,
                        'defect_augmented_rank':aug,'defect_cokernel_rank':aug-rank})
        print('prime',prime,'rank',rank,'augmented',aug,flush=True)
    report={'schema':'direct-splitting-fourform330-theta12-j8-second-j6-gate-mod-v1',
            'passed':True,'real_target_rows':660,'correction_columns':281,
            'two_prime_results':results,
            'bindings':{str(p.relative_to(ROOT)):sha(p)
                        for p in (*paths,Path(__file__))},
            'boundary':'Modular grade-six necessary second-order gate for one fixed first-lift witness. Characteristic-zero identity or solution and independent replay are required; other first-lift representatives remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'results':results}),flush=True)


if __name__=='__main__':main()
