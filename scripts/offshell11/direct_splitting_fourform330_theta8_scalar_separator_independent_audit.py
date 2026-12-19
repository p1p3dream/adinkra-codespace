#!/usr/bin/env python3
"""Exact independent scalar row relation and omitted-source support audit."""
from __future__ import annotations

import gzip
import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import direct_splitting_fourform330_scalar_gate as scalar_gate

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
PRIMARY=BASE/'theta8_exact_selected_lift_scalar_separator.json'
PULL=BASE/'theta8_allsource_theta10_obstruction_pullback.json'
SELECTED=BASE/'theta8_leading_selected_rows.json'
PREFLIGHT=BASE/'theta8_preflight.json'
SCALAR_TARGET=BASE/'theta8_leading_scalar_target.json'
OUT=BASE/'theta8_exact_selected_lift_scalar_separator_independent_audit.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(rows):
    pivots={}
    for old in rows:
        row={j:Fraction(v) for j,v in old.items() if v}
        while row:
            lead=min(row)
            if lead not in pivots:
                scale=row[lead]
                pivots[lead]={j:v/scale for j,v in row.items()}
                break
            factor=row[lead]
            for j,v in pivots[lead].items():
                nxt=row.get(j,0)-factor*v
                if nxt:row[j]=nxt
                else:row.pop(j,None)
    return len(pivots)


def main():
    primary=json.loads(PRIMARY.read_text());pull=json.loads(PULL.read_text())
    selected_rows=json.loads(SELECTED.read_text());pre=json.loads(PREFLIGHT.read_text())
    scalar_target=json.loads(SCALAR_TARGET.read_text())
    assert all(x['passed'] for x in (primary,pull,pre,scalar_target))
    assert len(selected_rows['rows'])==4000
    selected_grades={((mask&65535).bit_count()) for a,alpha,mask in selected_rows['rows']}
    assert selected_grades=={3,4}
    assert all((mask&65535).bit_count()==3 for basis in scalar_target['physical_basis'] for mask,*_ in basis)
    counts=[row['physical_total'] for row in pre['theta8_source_by_radical_degree']]
    assert counts==[3,15,32,57,66,57,32,15,3]
    outer=(0,1,2,6,7,8)
    assert sum(counts[k] for k in outer)==100 and sum(counts[3:6])==180
    assert all(not ({k-1,k}&selected_grades) for k in outer)
    assert all(3 not in {k-2,k-1,k} for k in outer)
    g,c,h=scalar_gate.frame()
    momentum=c@g[1]
    entries=[(beta,rho,int(momentum[beta,rho])) for beta in range(32) for rho in range(32) if momentum[beta,rho]]
    assert len(entries)==16 and all(beta>=16 and rho>=16 for beta,rho,_ in entries)
    assert all(k not in (3,4,5) for k in outer)
    # Momentum multiplication adds one physical active spinor and therefore
    # preserves source radical k. Hence omitted outer channels have no j3..5
    # target response in the theta10 cokernel sectors.

    selected={}
    hashes={str(p.relative_to(ROOT)):sha(p) for p in (PRIMARY,PULL,SELECTED,PREFLIGHT,SCALAR_TARGET)}
    for path in sorted(BASE.glob('theta8_*selected_symbol_k*.json')):
        receipt=json.loads(path.read_text())
        if not receipt.get('passed') or receipt.get('selected_rows')!=4000 or receipt['k'] not in (3,4,5):continue
        payload=ROOT/receipt['payload']
        assert sha(payload)==receipt['payload_sha256']
        hashes[str(path.relative_to(ROOT))]=sha(path)
        hashes[str(payload.relative_to(ROOT))]=sha(payload)
        with gzip.open(payload,'rt') as stream: columns=json.load(stream)['columns']
        for column in columns:
            key=(column['k'],column['branch'],column['copy'])
            values={2*i+part:Fraction(*value) for i,real,imag in column['rows']
                    for part,value in enumerate((real,imag)) if value[0]}
            if key in selected:assert selected[key]==values
            selected[key]=values
    labels=[tuple(x) for x in pull['source_labels']]
    assert len(labels)==len(set(labels))==len(selected)==180 and set(labels)==set(selected)
    # Rebuild both scalar relations from the original selected payload columns,
    # not from the producer's matrix rows.
    rel_reports=[]
    for relation in primary['scalar_relations']:
        coord=relation['scalar_coordinate']
        weights={i:Fraction(n,d) for i,n,d in relation['relation_weights']}
        assert weights[8012+coord]==1
        assert len(weights)==61 and len([i for i in weights if 8000<=i<8012])==6
        for col,label in enumerate(labels):
            value=Fraction(0)
            for i,weight in weights.items():
                if i<8000:value+=weight*selected[label].get(i,0)
                elif i<8012:value+=weight*Fraction(*pull['obstruction_columns'][col][i-8000])
                else:value+=weight*Fraction(*pull['scalar_columns'][col][i-8012])
            assert value==0,(coord,col,label,value)
        rel_reports.append({'scalar_coordinate':coord,'all_active_columns_zero':180,
                            'selected_rows_used':sum(i<8000 for i in weights),
                            'obstruction_rows_used':sum(8000<=i<8012 for i in weights)})
    # Independently stream exact row rank on the 180 active source labels.
    source_rows=defaultdict(dict)
    for col,label in enumerate(labels):
        for i,value in selected[label].items():source_rows[i][col]=value
        for i,pair in enumerate(pull['obstruction_columns'][col]):
            v=Fraction(*pair)
            if v:source_rows[8000+i][col]=v
    selected_rank=rank(source_rows.get(i,{}) for i in range(8000))
    joint_rank=rank(source_rows.get(i,{}) for i in range(8012))
    assert (selected_rank,joint_rank)==(64,75)
    mutation=next((i,j,v) for i,row in source_rows.items() if i<8000 for j,v in row.items() if v)
    result={'schema':'direct-splitting-fourform330-theta8-scalar-separator-independent-audit-v1',
            'passed':True,'active_source_channels':180,'outer_source_channels':100,
            'source_radical_multiplicities':counts,'selected_target_grades':sorted(selected_grades),
            'momentum_active_entries':entries,'scalar_target_radical_degree':3,
            'exact_selected_rank':selected_rank,'exact_selected_plus_obstruction_rank':joint_rank,
            'two_scalar_relations':rel_reports,
            'one_selected_payload_mutation':{'row':mutation[0],'column':mutation[1],
                                              'nonzero_delta':str(mutation[2])},
            'scope':'Both exact scalar rows lie in selected p0-symbol plus theta10-cokernel rowspace on all180 inner channels. The other100 channels vanish on these rows by radical support, since momentum adds only active spinors. This is a necessary first-lift scalar exclusion, not a higher-leading, C_sigma or physical-quotient claim.',
            'input_sha256':hashes}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))


if __name__=='__main__':main()
