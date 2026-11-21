#!/usr/bin/env python3
"""Exact rational kernel on the certified selected theta-six pivot rows."""
import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_theta5_sextic_affine_rank as loader
from p06_selector_n1_128_right128_total768_highest import exact_kernel

OUT=ROOT/'results/direct_splitting_fourform330_d1_20261031/theta6_selected_kernel.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    columns=loader.load_columns(sextic.SELECTED_PAYLOAD)
    receipt=json.loads(sextic.OUT.read_text())
    pivots=[((a,alpha,mask),component)
            for a,alpha,mask,component in receipt['compact_rank_witness']['rows']]
    rows=defaultdict(dict)
    for row_index,key in enumerate(pivots):
        for column_index,column in enumerate(columns):
            value=column.get(key[0],(0,0))[key[1]]
            if value:rows[row_index][column_index]=value
    rank,basis=exact_kernel(rows,len(columns))
    if rank!=82 or len(basis)!=23:raise AssertionError((rank,len(basis)))
    full_selected_failures=[]
    for j,vector in enumerate(basis):
        out=defaultdict(int)
        for index,coefficient in enumerate(vector):
            if not coefficient:continue
            for key,pair in columns[index].items():
                out[(key,0)]+=coefficient*pair[0]
                out[(key,1)]+=coefficient*pair[1]
        failures=sum(value!=0 for value in out.values())
        full_selected_failures.append(failures)
    if any(full_selected_failures):
        raise AssertionError(('selected-row relation fails',full_selected_failures))
    report={'schema':'direct-splitting-fourform330-320-theta6-selected-kernel-v1',
            'passed':True,'selected_pivot_rank':rank,'selected_kernel_dimension':len(basis),
            'basis':basis,
            'basis_support':[sum(value!=0 for value in vector) for vector in basis],
            'full_selected_residuals':full_selected_failures,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (sextic.OUT,sextic.SELECTED_PAYLOAD)},
            'boundary':'Exact rational relations on every selected row, not yet on all projected target rows. A nonzero L330 image of one such vector still requires full-row P320 verification before promotion.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'rank':rank,'kernel_dimension':len(basis),
                      'basis_support':report['basis_support']}))


if __name__=='__main__':main()
