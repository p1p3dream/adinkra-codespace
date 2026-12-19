#!/usr/bin/env python3
"""Modular pre-screen of central theta-eight symbol and scalar map."""
import gzip
import hashlib
import json
from collections import Counter
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta8_leading_central_rank.json'
PRIMES=(65521,65537)
EXPECTED={(3,'36'):11,(3,'84p'):15,(3,'84n'):15,(3,'126'):16,
          (4,'36'):11,(4,'84p'):17,(4,'84n'):17,(4,'126'):21,
          (5,'36'):11,(5,'84p'):15,(5,'84n'):15,(5,'126'):16}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def modrank(columns,prime,include_scalar):
    dimension=8000+(2 if include_scalar else 0)
    pivots={}
    for rows,values in columns:
        vector=[0]*dimension
        for row,real,imag in rows:
            for component,(num,den) in enumerate((real,imag)):
                vector[2*row+component]=num*pow(den,-1,prime)%prime
        if include_scalar:
            for j,(num,den) in enumerate(values):
                vector[8000+j]=num*pow(den,-1,prime)%prime
        for pivot in sorted(pivots):
            basis=pivots[pivot]
            scale=vector[pivot]
            if scale:
                for i in range(pivot,dimension):
                    vector[i]=(vector[i]-scale*basis[i])%prime
        pivot=next((i for i,x in enumerate(vector) if x),None)
        if pivot is not None:
            scale=pow(vector[pivot],-1,prime)
            pivots[pivot]=[x*scale%prime if i>=pivot else 0
                           for i,x in enumerate(vector)]
    return len(pivots)


def main():
    rows_receipt=json.loads((BASE/'theta8_leading_selected_rows.json').read_text())
    if not rows_receipt['passed'] or len(rows_receipt['rows'])!=4000:
        raise AssertionError('selected row contract')
    columns={};inputs=[];duplicate_matches=0
    for symbol_path in sorted(BASE.glob('theta8_*selected_symbol_k*.json')):
        symbol=json.loads(symbol_path.read_text())
        if not symbol.get('passed') or symbol.get('selected_rows')!=4000:
            continue
        if symbol['k'] not in (3,4,5):continue
        stem=symbol_path.stem.replace('selected_symbol','l_probe')
        l_path=BASE/f'{stem}.json'
        if not l_path.exists():continue
        l=json.loads(l_path.read_text())
        if not l['passed'] or l['coordinate_masks']!=[516096,1468416]:
            raise AssertionError('L target coordinate contract')
        payload_path=ROOT/symbol['payload']
        if sha(payload_path)!=symbol['payload_sha256']:
            raise AssertionError('symbol payload hash')
        with gzip.open(payload_path,'rt') as handle:
            payload=json.load(handle)['columns']
        if len(payload)!=len(l['coordinate_values']):
            raise AssertionError('L/symbol column count')
        for index,(source,values) in enumerate(zip(payload,l['coordinate_values'])):
            if 'column_labels' in l and l['column_labels'][index] != [source['branch'],source['copy']]:
                raise AssertionError('L/symbol branch-copy alignment')
            key=(source['k'],source['branch'],source['copy'])
            if any(x[1][0] for x in values):
                raise AssertionError('imaginary invariant scalar coordinate')
            column_rows=[(entry[0],entry[1],entry[2])
                         for entry in source['rows']]
            candidate=(column_rows,[x[0] for x in values])
            if key in columns:
                if columns[key]!=candidate:
                    raise AssertionError(('duplicate source mismatch',key))
                duplicate_matches+=1
            else:
                columns[key]=candidate
        inputs.extend((symbol_path,payload_path,l_path))
    counts=Counter((k,label) for k,label,_ in columns)
    if any(count>EXPECTED[key] for key,count in counts.items()):
        raise AssertionError('source coverage excess')
    order=sorted(columns)
    ordered=[columns[key] for key in order]
    ranks={}
    for prime in PRIMES:
        symbol=modrank(ordered,prime,False)
        augmented=modrank(ordered,prime,True)
        if symbol>264 or augmented>symbol+2:
            raise AssertionError(('character/rank bound',prime,symbol,augmented))
        ranks[str(prime)]={'selected_symbol':symbol,'with_two_L_rows':augmented,
                           'selected_kernel_scalar_rank':augmented-symbol}
    report={
        'schema':'direct-splitting-fourform330-320-theta8-leading-central-rank-v2',
        'passed':True,'source_columns':len(order),
        'exact_duplicate_source_matches':duplicate_matches,
        'expected_central_source_columns':sum(EXPECTED.values()),
        'coverage':{f'{k}:{label}':counts[k,label]
                    for k,label in sorted(EXPECTED)},
        'expected_coverage':{f'{k}:{label}':value
                             for (k,label),value in sorted(EXPECTED.items())},
        'modular_ranks':ranks,
        'column_labels':[list(key) for key in order],
        'bindings':{str(path.relative_to(ROOT)):sha(path)
                    for path in (BASE/'theta8_leading_selected_rows.json',*inputs)},
        'boundary':'Selected 4000 complex central target coordinates, split '
                   'into 8000 rational real/imaginary rows, and modular '
                   'primes only. The complex singlet capacity132 implies '
                   'only a loose real split cap264. '
                   'A scalar-positive selected kernel is not a full P320 '
                   'symbol solution. A zero scalar rank at finite primes '
                   'requires an exact rational separator before no-go.',
    }
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'columns':len(order),'ranks':ranks}))


if __name__=='__main__':main()
