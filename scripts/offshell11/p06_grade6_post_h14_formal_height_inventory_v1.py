#!/usr/bin/env python3
"""Exact selected 32-plane and formal higher-height support for grade six."""
import hashlib
import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
from p06_selector_n1_128_right128_total768_highest import exact_kernel

P06 = ROOT / 'docs/11d-offshell-work/P06'
OUT = P06 / 'actual-image-curvature-fourform-grade6-post-h14-formal-height-inventory-v1.json'
FILES = {
    'manifest': 'actual-image-curvature-fourform-grade6-full56-source-manifest-v1.json',
    'rank': 'actual-image-curvature-fourform-grade6-full56-allcharge-remote-rank-v1.json',
    'h2': 'actual-image-curvature-fourform-grade6-h2-four-row-necessary-binder-v1.json',
    'h4': 'actual-image-curvature-fourform-grade6-h4-six-row-necessary-binder-v1.json',
    'h6': 'actual-image-curvature-fourform-grade6-h6-three-reuse-forward-v1.json',
    'h8': 'actual-image-curvature-fourform-grade6-h8-five-reuse-forward-preflight-v1.json',
    'h10': 'actual-image-curvature-fourform-grade6-h10-three-reuse-forward-preflight-v1.json',
    'h12': 'actual-image-curvature-fourform-grade6-h12-weighted-factor-forward-preflight-v1.json',
    'h14': 'actual-image-curvature-fourform-grade6-h14-two-reuse-forward-preflight-v1.json',
    'binder': 'actual-image-curvature-fourform-grade6-h14-two-row-necessary-binder-v1.json',
}
I2=(25,26,27,43)
I4=(14,15,16,17,18,37,38,39,49)
I6=(5,6,7,8,9,10,28,29,30,31,32,33,44,45,46,47,52)
I8=(2,3,19,20,21,22,40,41,50)
I10=(1,11,12,13,34,35,36,48,53,55)
I12=(0,4,23,24,42,51,54)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def expand(indices, values):
    row=[0]*56
    for i, value in zip(indices, values):
        row[i]=int(value)
    return row


def literal(receipt, indices):
    if [entry['index'] for entry in receipt['records']] != list(indices):
        raise AssertionError('source record order')
    return [expand(indices, [entry['row_numerators'][f'{a}:{b}']
                              for entry in receipt['records']])
            for a,b in receipt['literal_rows']]


def formal_heights(entry):
    q, theta, power = entry['q'], entry['theta'], entry['s_power']
    free = 32-theta
    out=[]
    for radical in range(17):
        excess=q-1+radical-free//2
        if (0 <= free-radical <= 16 and excess >= 0 and excess % 2 == 0
                and excess//2 >= power):
            out.append(radical+excess)
    return sorted(set(out))


def main():
    paths={key:P06/name for key,name in FILES.items()}
    data={key:json.loads(path.read_text()) for key,path in paths.items()}
    if not all(entry['passed'] for entry in data.values()):
        raise AssertionError('input receipt')
    if len(data['manifest']['entries']) != 56 or data['binder']['branches']['plus']['selected_necessary_rank'] != 24:
        raise AssertionError('grade-six ABI')
    rows2=[expand(I2,entry['source_numerators']) for entry in data['h2']['selected_rows']]
    rows4=[expand(I4,entry['nine_source_numerators']) for entry in data['h4']['six_selected_rows']]
    rows6=literal(data['h6'],I6)
    rows8=literal(data['h8'],I4+I8)
    rows10=literal(data['h10'],I6+I10)
    rows14=literal(data['h14'],I6+I10)
    if rows14[0] != rows10[0]:
        raise AssertionError('h14 duplicate row')
    source_heights={entry['index']:formal_heights(entry)
                    for entry in data['manifest']['entries']}
    result={}
    for sign in ('plus','minus'):
        rows_c=[entry['row'] for entry in data['rank']['branches'][sign]['C_witnesses']]
        weighted=expand(I4+I8+I12,
                        [int(entry['weighted_source_numerators'][sign])
                         for entry in data['h12']['records']])
        selected=rows_c+rows2+rows4+rows6+rows8+rows10+[weighted]+rows14
        matrix={i:{j:value for j,value in enumerate(row) if value}
                for i,row in enumerate(selected)}
        rank,basis=exact_kernel(matrix,56)
        if rank != 24 or len(basis) != 32:
            raise AssertionError(('selected exact rank',sign,rank))
        if any(sum(value*vector[j] for j,value in row.items())
               for row in matrix.values() for vector in basis):
            raise AssertionError('basis relation')
        by_height={}
        for height in range(0,33,2):
            indices=[index for index in range(56) if height in source_heights[index]]
            projection={i:{j:vector[index] for j,vector in enumerate(basis)
                           if vector[index]}
                        for i,index in enumerate(indices)}
            projected_rank,_=exact_kernel(projection,32)
            by_height[str(height)]={'candidate_indices':indices,
                                    'candidate_count':len(indices),
                                    'formal_projection_rank':projected_rank}
        result[sign]={'selected_exact_rank':rank,
                      'necessary_source_dimension':len(basis),
                      'source_basis':basis,
                      'formal_heights':by_height}
    report={'schema':'p06-grade6-post-h14-formal-height-inventory-v1',
            'passed':True,'branches':result,
            'input_sha256':{str(path.relative_to(ROOT)):sha(path)
                            for path in paths.values()},
            'scope':'Exact characteristic-zero kernel of all 24 archived correction-clean selected source equations and formal fixed-N higher-height coordinate projection on the 32-plane. This is source-coordinate capacity only, not actual split jets, target rows, ambient correction quotient, selector survival or exclusion.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'ranks':{sign:{h:row['formal_projection_rank']
                                     for h,row in item['formal_heights'].items()}
                               for sign,item in result.items()}}))


if __name__=='__main__':
    main()
