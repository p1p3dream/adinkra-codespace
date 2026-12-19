#!/usr/bin/env python3
"""Exact nonzero inventory for the grade-six scalar source images."""
import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta12_j6_scalar_source_inventory_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    sectors=[];paths=[]
    for k in (6,7,8):
        for branch in ('36','84p','84n','126'):
            path=BASE/f'theta12_j6_scalar_source_k{k}_{branch}_v1.json'
            data=json.loads(path.read_text());paths.append(path)
            assert data['passed'] and data['target_radical_degree']==6
            values=data['scalar_pivot_values_rational_pairs']
            nonzero=[i for i,column in enumerate(values)
                     if any(re[0] or im[0] for re,im in column)]
            assert all(len(column)==2 for column in values)
            sectors.append({'source_radical_degree':k,'branch':branch,
                            'copies':len(values),'nonzero_copies':nonzero,
                            'nonzero_count':len(nonzero)})
    assert [(x['source_radical_degree'],x['branch']) for x in sectors
            if x['nonzero_count']]==[(6,'84p'),(7,'36'),(7,'126'),(8,'84n')]
    report={'schema':'direct-splitting-fourform330-theta12-j6-scalar-source-inventory-v1',
            'passed':True,'sectors':sectors,
            'nonzero_sectors':4,'zero_sectors':8,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in [*paths,Path(__file__)]},
            'boundary':'Exact zero/nonzero source-image inventory. Printed nonzero counts in the sector producer logs are not used; they test encoded denominator entries and overcount zero fractions.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'nonzero_sectors':4}))


if __name__=='__main__':main()
