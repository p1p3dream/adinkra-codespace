#!/usr/bin/env python3
"""Grade-eight scalar test through every target grade of the first lift."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j8_on_j11_gate_mod_v1 import (
    assemble_j11,BASE,BRANCHES)
from direct_splitting_fourform330_theta12_whole_low_gate_mod_v1 import rank_mod

OUT=BASE/'theta12_j8_final_lift_j13_mod_v1.json'
CORRECTION12={'36':0,'84p':6,'84n':13,'126':20}
CORRECTION13={'36':0,'84p':2,'84n':4,'126':6}
CORRECTION14={'36':0,'84p':1,'84n':2}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def add_block(rows,path,rowstart,colstart,count):
    data=json.loads(path.read_text())
    assert data['passed'] and data['target_rows']==count
    for copy,values in enumerate(data['projected_values_rational_pairs']):
        for i,(re,im) in enumerate(values):
            rows[rowstart+2*i][colstart+copy]=Fraction(*re)
            rows[rowstart+2*i+1][colstart+copy]=Fraction(*im)


def assemble_j12():
    old,scalar,paths=assemble_j11()
    rows=[row+[Fraction(0)]*8 for row in old]
    lift=[[Fraction(0)]*2644 for _ in range(24)]
    for target,start,count in (('16',0,4),('128',8,8)):
        path=BASE/f'theta12_momentum_k12_126_j12_{target}_compact_v1.json'
        paths.append(path)
        add_block(lift,path,start,2610,count)
        for _,branch in BRANCHES:
            for k,colstart in ((12,2611+CORRECTION12[branch]),
                               (13,2636+CORRECTION13[branch])):
                path=BASE/f'theta14_correction_k{k}_{branch}_j12_{target}_compact_v1.json'
                paths.append(path)
                add_block(lift,path,start,colstart,count)
    rows.extend(lift)
    scalar=[row+[Fraction(0)]*8 for row in scalar]
    assert len(rows)==6096 and all(len(row)==2644 for row in rows)
    return rows,scalar,paths


def assemble_j13():
    old,scalar,paths=assemble_j12()
    rows=[row+[Fraction(0)]*3 for row in old]
    lift=[[Fraction(0)]*2647 for _ in range(4)]
    for _,branch in BRANCHES:
        path=BASE/f'theta14_correction_k13_{branch}_j13_128_compact_v1.json'
        paths.append(path)
        add_block(lift,path,0,2636+CORRECTION13[branch],2)
        if branch!='126':
            path=BASE/f'theta14_correction_k14_{branch}_j13_128_compact_v1.json'
            paths.append(path)
            add_block(lift,path,0,2644+CORRECTION14[branch],2)
    rows.extend(lift)
    scalar=[row+[Fraction(0)]*3 for row in scalar]
    assert len(rows)==6100 and all(len(row)==2647 for row in rows)
    return rows,scalar,paths


def main():
    results=[];allpaths=[]
    for j,assembler,width,height in ((12,assemble_j12,2644,6096),
                                     (13,assemble_j13,2647,6100)):
        rows,scalar,paths=assembler();allpaths.extend(paths)
        assert len(rows)==height and all(len(row)==width for row in rows)
        prime_results=[]
        for prime in (65519,65521):
            rank=rank_mod(rows,prime)
            augmented=rank_mod([*rows,*scalar],prime)
            prime_results.append({'prime':prime,'gate_rank':rank,
                                  'scalar_augmented_rank':augmented,
                                  'scalar_rank_on_gate_kernel':augmented-rank})
        results.append({'target_grade_through':j,'rows':height,'columns':width,
                        'two_prime_results':prime_results})
        print('target grade',j,prime_results,flush=True)
    report={'schema':'direct-splitting-fourform330-theta12-j8-final-lift-j13-mod-v1',
            'passed':True,'gate_results':results,
            'all_target_grades_through_13_included':True,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in set([*allpaths,Path(__file__)])},
            'boundary':'Modular fixed-null-momentum full first-lift necessary gate for the strict fourform330 parent. Exact certificate or witness, independent replay, higher momentum orders and off-shell closure remain separate.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'results':results}),flush=True)


if __name__=='__main__':main()
