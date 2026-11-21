#!/usr/bin/env python3
"""Audit every omitted operator sector at target grade eleven."""
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_adjoint_sector as symbol
import direct_splitting_fourform330_d1_320_theta10_momentum_pullback as momentum

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta12_j11_omitted_query_zero_v1.json'
CHAR=BASE/'theta12_character_preflight_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    char=json.loads(CHAR.read_text())['radical_graded_counts']
    assert char['theta11_symbol_target'][11]['16']==0
    assert char['theta12_leading_source'][12]['36']==0
    assert char['theta12_leading_source'][12]['84']==0
    rows=[];paths=[Path(__file__),CHAR]
    for mode,operator,degree,grades,targets in (
            ('symbol',symbol,12,tuple(range(0,11)),('128',)),
            ('momentum',momentum,12,(*range(0,11),12),('16','128')),
            ('correction',symbol,14,(*range(0,11),13,14),('16','128'))):
        for k in grades:
            for branch in ('36','84p','84n','126'):
                label='84' if branch.startswith('84') else branch
                for target in targets:
                    pair=(BASE/'theta11_pair_j11_128.json' if mode=='symbol'
                          else BASE/f'theta13_first_lift_pair_j11_{target}_v1.json')
                    paths.append(pair)
                    query,terms,_,_=operator.query(
                        k,label,branch,11,target,degree=degree,
                        pair_path_override=pair)
                    keys=sum(map(len,query.values()))
                    assert terms==keys==0,(mode,k,branch,target,terms,keys)
                    rows.append({'mode':mode,'source_grade':k,'branch':branch,
                                 'target_type':target,'query_terms':terms,
                                 'abstract_keys':keys})
    report={'schema':'direct-splitting-fourform330-theta12-j11-omitted-query-zero-v1',
            'passed':True,'empty_cases':len(rows),'cases':rows,
            'absent_character_channels':['theta11_j11_type16',
                                         'theta12_k12_type36','theta12_k12_type84'],
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in set(paths)},
            'boundary':'Exact preprojection emptiness and character absence for omitted target-grade-eleven channels. Higher momentum orders remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'empty_cases':len(rows)}))


if __name__=='__main__':main()
