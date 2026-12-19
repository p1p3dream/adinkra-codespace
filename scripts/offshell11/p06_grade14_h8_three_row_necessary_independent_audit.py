#!/usr/bin/env python3
"""Independent exact rank and ambient-correction audit of grade14 h8 gate."""
from __future__ import annotations
import hashlib
import json
from fractions import Fraction
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
P=ROOT/'docs/11d-offshell-work/P06'
PRIMARY=P/'actual-image-curvature-fourform-grade14-h8-three-row-necessary-reduction.json'
PREVIOUS=P/'actual-image-curvature-fourform-grade14-h6-three-row-necessary-reduction.json'
OUT=P/'actual-image-curvature-fourform-grade14-h8-three-row-necessary-independent-audit.json'
INDEPENDENT=(
 'actual-image-selector-grade14-h8-n7-fifth-independent-audit.json',
 'actual-image-selector-grade14-h8-n7-sixth-independent-audit.json',
 'actual-image-selector-grade14-h8-n7-seventh-independent-audit.json',
 'actual-image-selector-grade14-h8-n1-row2452-independent-audit.json',
 'actual-image-selector-grade14-h8-n3-row2452-independent-audit.json',
 'actual-image-selector-grade14-h8-n5-row2452-independent-audit.json',
 'actual-image-selector-n7-wick-independent-audit.json',
 'actual-image-selector-grade14-h8-new-row-positive-controls-independent-audit.json',
 'actual-image-curvature-fourform-grade14-h8-global-raw-rank3-independent-audit.json',
 'actual-image-curvature-fourform-grade14-h8-boost-gap-independent-audit.json',
)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rref(rows):
    a=[[Fraction(v) for v in row] for row in rows]
    m=len(a);n=len(a[0]); piv=[];i=0
    for j in range(n):
        p=next((k for k in range(i,m) if a[k][j]),None)
        if p is None:continue
        a[i],a[p]=a[p],a[i]
        z=a[i][j];a[i]=[v/z for v in a[i]]
        for k in range(m):
            if k!=i and a[k][j]:
                z=a[k][j];a[k]=[a[k][q]-z*a[i][q] for q in range(n)]
        piv.append(j);i+=1
        if i==m:break
    return a,piv
def rank(rows):return len(rref(rows)[1])
def nullspace(rows):
    a,piv=rref(rows);n=len(rows[0]);free=[j for j in range(n) if j not in piv]
    return [[Fraction(1 if j==f else 0) if j in free else -a[piv.index(j)][f] for j in range(n)] for f in free]
def det3(a):
    return (a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])
            -a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])
            +a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]))
def main():
    primary=json.loads(PRIMARY.read_text());prior=json.loads(PREVIOUS.read_text())
    assert primary['passed'] and prior['passed']
    paths=[P/name for name in INDEPENDENT]
    for path in paths:assert json.loads(path.read_text())['passed'],path
    for degree,count in ((1,636),(3,24484),(5,186679)):
        x=json.loads((P/f'actual-image-selector-grade14-h8-n{degree}-row2452-independent-audit.json').read_text())
        assert sum(v['raw_target_weight_columns'] for v in x['entries'])==count
    for name in ('fifth','sixth','seventh'):
        x=json.loads((P/f'actual-image-selector-grade14-h8-n7-{name}-independent-audit.json').read_text())
        assert sum(v['raw_target_weight_columns'] for v in x['entries'])==477743
    rows=[item['five_source_values'] for item in primary['selected_rows']]
    assert [item['input'] for item in primary['selected_rows']]==[2452,27031,54817]
    assert rank(rows)==3
    minor=det3([[row[j] for j in (0,4,1)] for row in rows])
    assert minor==primary['three_by_three_minor_on_q1_geometric_q1_extra_q3_geometric']==716016199160429040107520000
    branches={}
    for name in ('plus','minus'):
        old=prior['branches'][name]['remaining_source_basis'];saved=primary['branches'][name]['residual_source_basis']
        assert len(old)==5 and all(len(x)==20 for x in old)
        assert rank(old)==5
        restricted=[[sum(row[j]*old[k][i] for j,i in enumerate((0,2,4,6,8))) for k in range(5)] for row in rows]
        assert rank(restricted)==3
        kernel=nullspace(restricted);assert len(kernel)==2
        mapped=[[sum(kernel[a][j]*old[j][i] for j in range(5)) for i in range(20)] for a in range(2)]
        assert rank(mapped)==2 and rank(saved)==2 and rank(mapped+saved)==2
        assert primary['branches'][name]['necessary_remaining_dimension']==2
        branches[name]={'previous_dimension':5,'selected_rank':3,'remaining_dimension':2,
                        'saved_residual_span_matches_recomputed_kernel':True}
    source_sha={str(path.relative_to(ROOT)):sha(path) for path in (PRIMARY,PREVIOUS,*paths)}
    receipt={'schema':'p06-grade14-h8-three-row-necessary-independent-audit-v1','passed':True,
             'target_minor':minor,'n7_raw_weight_columns_each_row':477743,
             'row2452_lower_raw_weight_columns':{'N1':636,'N3':24484,'N5':186679},
             'branches':branches,
             'scope':'Independent full ambient raw-weight correction replay and exact three-row source-kernel rank. This is a necessary 5-to-2-dimensional reduction only on the selected common-parameter rows; h10, h9 corrections, other inputs, mixed grades, poles, and off-shell existence remain open.',
             'input_sha256':source_sha}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n');print(sha(OUT))
if __name__=='__main__':main()
