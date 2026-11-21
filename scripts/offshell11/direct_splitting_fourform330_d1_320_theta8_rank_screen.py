#!/usr/bin/env python3
"""Rank the checkpointed necessary theta-eight image against theta-seven residual."""
import gzip
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta8_selected_image as selected

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta8_rank_screen.json'
EXPECTED={2:32,3:57,4:66,5:57}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(columns,prime):
    basis={};chosen=[]
    for j,col in enumerate(columns):
        row={key:value%prime for key,value in col.items() if value%prime}
        while row:
            pivot=min(row);old=basis.get(pivot)
            if old is None:
                inv=pow(row[pivot],-1,prime)
                basis[pivot]={key:value*inv%prime for key,value in row.items()}
                chosen.append(j);break
            factor=row[pivot]
            row={key:(row.get(key,0)-factor*old.get(key,0))%prime
                 for key in row.keys()|old.keys()}
            row={key:value for key,value in row.items() if value}
    return len(basis),chosen


def main():
    residual_rows,keys,_=selected.screen_rows()
    residual={(a,alpha,mask,z):value for a,alpha,mask,re,im in residual_rows
              for z,value in enumerate((re,im)) if value}
    columns=[];labels=[];bindings={};seen={}
    for path in sorted(BASE.glob('theta8_selected_k*_*.json')):
        data=json.loads(path.read_text())
        if data.get('schema')!='direct-splitting-fourform330-320-theta8-selected-image-v1':continue
        payload=ROOT/data['payload']
        if sha(payload)!=data['payload_sha256']:raise AssertionError(('payload hash',path))
        with gzip.open(payload,'rt') as handle:records=json.load(handle)['columns']
        bindings[str(path.relative_to(ROOT))]=sha(path)
        for record in records:
            label=(record['k'],record['branch'],record['copy'])
            col={(a,alpha,mask,z):value for a,alpha,mask,re,im in record['rows']
                 for z,value in enumerate((re,im)) if value}
            if any(key[:3] not in keys for key in col):raise AssertionError('unsampled output')
            if label in seen:
                if col!=seen[label]:raise AssertionError(('inconsistent duplicate',label))
                continue
            seen[label]=col
            labels.append(label)
            columns.append(col)
    structural_path=BASE/'theta8_structural_support.json'
    structural=json.loads(structural_path.read_text())
    if not structural['passed'] or structural['residual_sha256']!=sha(selected.RESIDUAL):
        raise AssertionError('structural-support binding')
    bindings[str(structural_path.relative_to(ROOT))]=sha(structural_path)
    for k in EXPECTED:
        for label in ('36','84','126'):
            if structural['possible_residual_coordinates'][str(k)][label]:continue
            highest=BASE/f'theta8_highest_k{k}_{label}.json'
            if not highest.exists():continue
            highest_data=json.loads(highest.read_text())
            if not highest_data['passed']:raise AssertionError('highest')
            bindings[str(highest.relative_to(ROOT))]=sha(highest)
            branches=('84p','84n') if label=='84' else (label,)
            for branch in branches:
                for copy in range(highest_data['multiplicity']):
                    key=(k,branch,copy)
                    if key in seen:
                        if seen[key]:raise AssertionError(('structural zero violated',key))
                        continue
                    seen[key]={};labels.append(key);columns.append({})
    count=Counter(k for k,_,_ in labels)
    if any(count[k]>EXPECTED[k] for k in EXPECTED):raise AssertionError('channel overcount')
    covered=set().union(*(set(col) for col in columns)) if columns else set()
    uncovered=sorted(set(residual)-covered)
    ranks={}
    for prime in (65521,65537):
        n,chosen=rank(columns,prime)
        augmented,_=rank(columns+[residual],prime)
        ranks[str(prime)]={'source':n,'augmented':augmented,'pivot_columns':chosen}
    report={'schema':'direct-splitting-fourform330-320-theta8-necessary-rank-screen-v1',
            'passed':True,'complete':all(count[k]==EXPECTED[k] for k in EXPECTED),
            'channel_counts':{str(k):count[k] for k in EXPECTED},
            'selected_rows':len(residual_rows),'residual_selected_nonzero':len(residual),
            'residual_uncovered_by_all_loaded_columns':len(uncovered),
            'first_uncovered_residual_coordinate':list(uncovered[0]) if uncovered else None,
            'modular_ranks':ranks,'bindings':bindings,
            'residual_sha256':sha(selected.RESIDUAL),
            'boundary':'Selected rows only. Structural-zero channels vanish on the existing residual support but may be needed to cancel off-support spill from other columns in a full theta-seven equality. Modular source rank is a rational lower bound, not an upper bound. A modular augmented-rank gap alone is not a characteristic-zero exclusion without an exact rank bound or rational separator. Complete selected-row membership is only necessary for full lift.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'complete':report['complete'],'counts':report['channel_counts'],
                      'ranks':{p:[x['source'],x['augmented']] for p,x in ranks.items()}}))


if __name__=='__main__':main()
