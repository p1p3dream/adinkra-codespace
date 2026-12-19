#!/usr/bin/env python3
"""Certify omitted grade-twelve source and correction queries at target grade ten."""
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_adjoint_sector as symbol
import direct_splitting_fourform330_d1_320_theta10_momentum_pullback as momentum

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta12_j10_high_query_zero_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    rows=[];paths=[Path(__file__)]
    for mode,operator,degree in (('symbol',symbol,12),
                                 ('momentum',momentum,12),
                                 ('correction',symbol,14)):
        for branch in ('36','84p','84n','126'):
            label='84' if branch.startswith('84') else branch
            for target in ('16','128'):
                pair=(BASE/f'theta11_pair_j10_{target}.json'
                      if mode=='symbol' else
                      BASE/f'theta13_first_lift_pair_j10_{target}_v1.json')
                paths.append(pair)
                query,terms,_,_=operator.query(
                    12,label,branch,10,target,degree=degree,
                    pair_path_override=pair)
                keys=sum(map(len,query.values()))
                assert terms==keys==0,(mode,branch,target,terms,keys)
                rows.append({'mode':mode,'source_grade':12,'branch':branch,
                             'target_type':target,'query_terms':terms,
                             'abstract_keys':keys})
    report={'schema':'direct-splitting-fourform330-theta12-j10-high-query-zero-v1',
            'passed':True,'empty_cases':len(rows),'cases':rows,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in set(paths)},
            'boundary':'Preprojection query emptiness for grade-twelve columns at target grade ten. Does not establish first-lift compatibility.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'empty_cases':len(rows)}))


if __name__=='__main__':main()
