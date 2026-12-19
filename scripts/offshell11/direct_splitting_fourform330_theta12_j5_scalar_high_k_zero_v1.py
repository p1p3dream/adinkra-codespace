#!/usr/bin/env python3
"""Certify that source radical grades eight through twelve have no j5 scalar query."""
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta10_scalar_all_sector as sector

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
TARGET=BASE/'theta12_scalar_target_theta10_j5_basis_v1.json'
OUT=BASE/'theta12_j5_scalar_high_k_zero_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    target=json.loads(TARGET.read_text())
    assert target['passed'] and target['invariant_dimension']==5
    rows=[]
    for k in range(8,13):
        for branch in ('36','84p','84n','126'):
            label='84' if branch.startswith('84') else branch
            query,terms,coordinates=sector.query(
                5,k,label,branch,degree=12,
                masks_override=target['coordinate_masks'])
            keys=sum(map(len,query.values()))
            assert terms==keys==0 and coordinates==5
            rows.append({'source_radical_degree':k,'branch':branch,
                         'original_query_terms':terms,
                         'distinct_abstract_query_keys':keys})
    report={'schema':'direct-splitting-fourform330-theta12-j5-scalar-high-k-zero-v1',
            'passed':True,'target_radical_degree':5,
            'target_scalar_coordinates':5,'sectors':rows,
            'all_20_high_k_queries_empty':True,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (TARGET,Path(__file__))},
            'boundary':'Exact pre-projection query emptiness for k8..12 in four strict-parent branches; no Lorentz highest-basis assumption needed. This only closes the j5 scalar coordinate map, not higher target equations.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'empty_sectors':len(rows)}))


if __name__=='__main__':main()
