#!/usr/bin/env python3
"""Necessary selected-symbol plus theta10-cokernel scalar rowspace test."""
import gzip
import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
PULL=BASE/'theta8_allsource_theta10_obstruction_pullback.json'
ROWS=BASE/'theta8_leading_selected_rows.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(columns,prime,include_obstruction,include_scalar):
    pivots={}
    for selected,obstruction,scalar in columns:
        row={i:value[0]*pow(value[1],-1,prime)%prime
             for i,value in selected.items() if value[0]%prime}
        if include_obstruction:
            for i,(n,d) in enumerate(obstruction):
                value=n*pow(d,-1,prime)%prime
                if value:row[8000+i]=value
        if include_scalar:
            for i,(n,d) in enumerate(scalar):
                value=n*pow(d,-1,prime)%prime
                if value:row[8012+i]=value
        while row:
            lead=min(row)
            old=pivots.get(lead)
            if old is None:
                inverse=pow(row[lead],-1,prime)
                pivots[lead]={i:value*inverse%prime for i,value in row.items()}
                break
            factor=row[lead]
            for i,value in old.items():
                next_value=(row.get(i,0)-factor*value)%prime
                if next_value:row[i]=next_value
                else:row.pop(i,None)
    return len(pivots)


def main():
    pull=json.loads(PULL.read_text())
    rows=json.loads(ROWS.read_text())
    if pull['source_channels']!=180 or len(rows['rows'])!=4000:
        raise AssertionError('source/selected target capacity')
    selected={};bindings={str(PULL.relative_to(ROOT)):sha(PULL),
                          str(ROWS.relative_to(ROOT)):sha(ROWS)}
    for receipt_path in sorted(BASE.glob('theta8_*selected_symbol_k*.json')):
        receipt=json.loads(receipt_path.read_text())
        if not receipt.get('passed') or receipt.get('selected_rows')!=4000 \
                or receipt['k'] not in (3,4,5):continue
        payload=ROOT/receipt['payload']
        if sha(payload)!=receipt['payload_sha256']:
            raise AssertionError('selected payload hash')
        bindings[str(receipt_path.relative_to(ROOT))]=sha(receipt_path)
        bindings[str(payload.relative_to(ROOT))]=sha(payload)
        with gzip.open(payload,'rt') as handle:records=json.load(handle)['columns']
        for record in records:
            label=(record['k'],record['branch'],record['copy'])
            column={2*row+part:value for row,real,imag in record['rows']
                    for part,value in enumerate((real,imag)) if value[0]}
            if label in selected and selected[label]!=column:
                raise AssertionError(('duplicate selected source',label))
            selected[label]=column
    columns=[]
    for label,obstruction,scalar in zip(pull['source_labels'],
                                        pull['obstruction_columns'],
                                        pull['scalar_columns']):
        key=tuple(label)
        if key not in selected:raise AssertionError(('missing source',key))
        columns.append((selected[key],obstruction,scalar))
    if len(columns)!=180 or len(selected)!=180:
        raise AssertionError('complete selected source')
    primes={}
    for prime in (65521,65537,65539):
        base=rank(columns,prime,False,False)
        with_obs=rank(columns,prime,True,False)
        with_scalar=rank(columns,prime,True,True)
        primes[str(prime)]={'selected_symbol':base,
                            'selected_plus_obstruction':with_obs,
                            'selected_plus_obstruction_plus_scalar':with_scalar,
                            'remaining_scalar_rank':with_scalar-with_obs}
    out=BASE/'theta8_selected_symbol_obstruction_rank.json'
    report={'schema':'direct-splitting-fourform330-theta8-selected-symbol-obstruction-rank-v1',
            'passed':True,'source_channels':180,'selected_complex_target_rows':4000,
            'theta10_obstruction_rows':12,'scalar_rows':2,
            'modular_ranks':primes,'bindings':bindings,
            'boundary':'Selected 4000 complex p0 symbol rows are necessary only, not '
                       'a complete symbol basis. Modular ranks are characteristic-zero '
                       'lower bounds and cannot alone prove scalar exclusion.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'ranks':primes}),flush=True)


if __name__=='__main__':main()
