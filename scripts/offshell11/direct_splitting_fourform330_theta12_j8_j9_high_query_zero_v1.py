#!/usr/bin/env python3
"""Certify omitted high-grade source and correction queries are empty."""
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_adjoint_sector as symbol
import direct_splitting_fourform330_d1_320_theta10_momentum_pullback as momentum

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta12_j8_j9_high_query_zero_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    rows=[];paths=[Path(__file__)]
    for j,grades in ((8,(10,)),(9,(11,12))):
        for mode,operator,degree in (('symbol',symbol,12),
                                     ('momentum',momentum,12),
                                     ('correction',symbol,14)):
            for k in grades:
                for branch in ('36','84p','84n','126'):
                    label='84' if branch.startswith('84') else branch
                    for target in ('16','128'):
                        pair=(BASE/f'theta11_pair_j{j}_{target}.json'
                              if mode=='symbol' else
                              BASE/f'theta13_first_lift_pair_j{j}_{target}_v1.json')
                        paths.append(pair)
                        query,terms,_,_=operator.query(
                            k,label,branch,j,target,degree=degree,
                            pair_path_override=pair)
                        keys=sum(map(len,query.values()))
                        assert terms==keys==0,(j,mode,k,branch,target,terms,keys)
                        rows.append({'target_grade':j,'mode':mode,'source_grade':k,
                                     'branch':branch,'target_type':target,
                                     'query_terms':terms,'abstract_keys':keys})
    report={'schema':'direct-splitting-fourform330-theta12-j8-j9-high-query-zero-v1',
            'passed':True,'empty_cases':len(rows),'cases':rows,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in set(paths)},
            'boundary':'Preprojection query emptiness for omitted high-grade columns at target grades eight and nine. Does not establish first-lift compatibility.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'empty_cases':len(rows)}))


if __name__=='__main__':main()
