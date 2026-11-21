#!/usr/bin/env python3
"""Exact two-coordinate scalar certificate from selected d0 and lift obstructions."""
import gzip
import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
PULL=BASE/'theta8_allsource_theta10_obstruction_pullback.json'
ROWS=BASE/'theta8_leading_selected_rows.json'
MOD=BASE/'theta8_selected_symbol_obstruction_rank.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def subtract(out,old,scale):
    for i,value in old.items():
        next_value=out.get(i,0)-scale*value
        if next_value:out[i]=next_value
        else:out.pop(i,None)


def main():
    pull=json.loads(PULL.read_text())
    rows_contract=json.loads(ROWS.read_text())
    modular=json.loads(MOD.read_text())
    if (pull['source_channels'],len(rows_contract['rows']))!=(180,4000):
        raise AssertionError('source and selected-target counts')
    if any((mask&65535).bit_count() not in (3,4)
           for a,alpha,mask in rows_contract['rows']):
        raise AssertionError('selected target radical grades')
    bindings={str(path.relative_to(ROOT)):sha(path) for path in (PULL,ROWS,MOD)}
    selected={}
    for receipt_path in sorted(BASE.glob('theta8_*selected_symbol_k*.json')):
        receipt=json.loads(receipt_path.read_text())
        if not receipt.get('passed') or receipt.get('selected_rows')!=4000 \
                or receipt['k'] not in (3,4,5):continue
        payload=ROOT/receipt['payload']
        if sha(payload)!=receipt['payload_sha256']:
            raise AssertionError('selected payload binding')
        bindings[str(receipt_path.relative_to(ROOT))]=sha(receipt_path)
        bindings[str(payload.relative_to(ROOT))]=sha(payload)
        with gzip.open(payload,'rt') as handle:records=json.load(handle)['columns']
        for record in records:
            label=(record['k'],record['branch'],record['copy'])
            column={2*row+part:Fraction(*value)
                    for row,real,imag in record['rows']
                    for part,value in enumerate((real,imag)) if value[0]}
            if label in selected and selected[label]!=column:
                raise AssertionError(('duplicate source selected rows',label))
            selected[label]=column
    labels=[tuple(label) for label in pull['source_labels']]
    if len(labels)!=180 or set(labels)!=set(selected):
        raise AssertionError('all active source labels')
    source_columns=[selected[label] for label in labels]
    source_rows={}
    for col,column in enumerate(source_columns):
        for row,value in column.items():
            source_rows.setdefault(row,{})[col]=value
    for i in range(12):
        source_rows[8000+i]={col:Fraction(*values[i])
                             for col,values in enumerate(pull['obstruction_columns'])
                             if values[i][0]}
    for i in range(2):
        source_rows[8012+i]={col:Fraction(*values[i])
                             for col,values in enumerate(pull['scalar_columns'])
                             if values[i][0]}
    pivots={};rank_checkpoint={};relations=[]
    for row_id in range(8014):
        row=dict(source_rows.get(row_id,{}))
        expression={row_id:Fraction(1)}
        while row:
            pivot=min(row)
            old=pivots.get(pivot)
            if old is None:
                scale=row[pivot]
                pivots[pivot]=({i:value/scale for i,value in row.items()},
                               {i:value/scale for i,value in expression.items()})
                break
            scale=row[pivot]
            subtract(row,old[0],scale)
            subtract(expression,old[1],scale)
        if row_id==7999:rank_checkpoint['selected_symbol']=len(pivots)
        if row_id==8011:rank_checkpoint['selected_plus_obstruction']=len(pivots)
        if row_id>=8012:
            if row:raise AssertionError(('scalar not in exact rowspace',row_id))
            if expression.get(row_id)!=1:
                raise AssertionError('scalar relation normalization')
            for col in range(180):
                value=sum(weight*source_rows.get(i,{}).get(col,0)
                          for i,weight in expression.items())
                if value:raise AssertionError(('relation replay',row_id,col,value))
            relations.append({'scalar_coordinate':row_id-8012,
                              'support':len(expression)-1,
                              'selected_rows_used':sum(i<8000 for i in expression if i!=row_id),
                              'obstruction_rows_used':sum(8000<=i<8012 for i in expression),
                              'relation_weights':[[i,v.numerator,v.denominator]
                                                  for i,v in sorted(expression.items())]})
    rank_checkpoint['with_scalar']=len(pivots)
    if rank_checkpoint!={'selected_symbol':64,
                         'selected_plus_obstruction':75,
                         'with_scalar':75}:
        raise AssertionError(('exact rank discrepancy',rank_checkpoint))
    out=BASE/'theta8_exact_selected_lift_scalar_separator.json'
    report={'schema':'direct-splitting-fourform330-theta8-exact-selected-lift-scalar-separator-v1',
            'passed':True,'source_active_channels':180,
            'outer_source_channels_structurally_zero':100,
            'selected_complex_target_rows':4000,
            'selected_target_radical_degrees':[3,4],
            'correction_cokernel_rows':12,'scalar_coordinates':2,
            'exact_ranks':rank_checkpoint,'scalar_relations':relations,
            'bindings':bindings,
            'boundary':'Exact row relations on all180 k3..5 source channels. The '
                       'remaining100 theta8 channels have zero selected j3/j4 d0 rows, '
                       'zero L330 scalar coordinates and zero correction-cokernel '
                       'momentum pullback by radical-degree support. This is sufficient '
                       'to exclude regular first lifts of scalar-positive theta8-leading '
                       'symbols in this strict projected constraint, but says nothing '
                       'about higher-leading degree, C_sigma or physical quotient.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'ranks':rank_checkpoint,
                      'relation_supports':[r['support'] for r in relations],
                      'obstruction_rows_used':[r['obstruction_rows_used']
                                               for r in relations]}),flush=True)


if __name__=='__main__':main()
