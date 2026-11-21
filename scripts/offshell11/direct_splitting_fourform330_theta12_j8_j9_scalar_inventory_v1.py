#!/usr/bin/env python3
"""Audit complete exact scalar source images and higher-grade query emptiness."""
import argparse
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta10_scalar_all_sector as sector

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
BRANCHES=('36','84p','84n','126')


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('j',type=int,choices=(8,9))
    args=parser.parse_args();j=args.j
    target_path=BASE/f'theta12_scalar_target_theta10_j{j}_swap_v1.json'
    target=json.loads(target_path.read_text())
    assert target['passed'] and target['invariant_dimension']==1
    sectors=[];paths=[target_path,Path(__file__)]
    for k in range(j,j+3):
        for branch in BRANCHES:
            path=BASE/f'theta12_j{j}_scalar_source_k{k}_{branch}_v1.json'
            data=json.loads(path.read_text());paths.append(path)
            assert data['passed'] and data['target_radical_degree']==j
            values=data['scalar_pivot_values_rational_pairs']
            nonzero=[i for i,(re,im) in enumerate(values) if re[0] or im[0]]
            sectors.append({'source_radical_degree':k,'branch':branch,
                            'copies':len(values),'nonzero_copies':nonzero,
                            'nonzero_count':len(nonzero)})
    empty=[]
    for k in range(j+3,13):
        for branch in BRANCHES:
            label='84' if branch.startswith('84') else branch
            query,terms,coordinates=sector.query(
                j,k,label,branch,degree=12,
                masks_override=[target['coordinate_mask']])
            keys=sum(map(len,query.values()))
            assert terms==keys==0 and coordinates==1
            empty.append({'source_radical_degree':k,'branch':branch,
                          'original_query_terms':terms,
                          'distinct_abstract_query_keys':keys})
    report={'schema':'direct-splitting-fourform330-theta12-high-scalar-inventory-v1',
            'passed':True,'target_radical_degree':j,
            'sectors':sectors,'higher_grade_empty_sectors':empty,
            'nonzero_sectors':sum(x['nonzero_count']>0 for x in sectors),
            'zero_sectors':sum(x['nonzero_count']==0 for x in sectors),
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in paths},
            'boundary':'Complete exact source scalar-image inventory. First-lift compatibility is not tested.'}
    out=BASE/f'theta12_j{j}_scalar_source_inventory_v1.json'
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),
                      'sha256':sha(out),'nonzero_sectors':report['nonzero_sectors'],
                      'empty_high_sectors':len(empty)}))


if __name__=='__main__':main()
