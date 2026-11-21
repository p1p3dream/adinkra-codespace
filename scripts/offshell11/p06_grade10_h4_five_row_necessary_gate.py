#!/usr/bin/env python3
"""Five exact correction-clean h4 rows on the grade10 eleven-source span."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
SOURCES=P06/'actual-image-curvature-fourform-grade10-h4-eleven-source-inventory.json'
TARGET=P06/'actual-image-curvature-fourform-grade10-h4-eleven-source-dual-target-preflight.json'
H0=P06/'actual-image-curvature-fourform-grade10-h0-exact-height-rebound-gate-v2.json'
H2=P06/'actual-image-curvature-fourform-grade10-h2-complete-four-source-necessary-gate-v2.json'
N3=[P06/f'actual-image-selector-grade18-h4-n3-{word}-row-independent-audit.json'
    for word in ('first','second','third')]+[
    P06/'actual-image-selector-grade14-h4-n3-first-raw-independent-audit.json',
    P06/'actual-image-selector-grade14-h4-n3-second-raw-independent-audit.json']
N1=[P06/'actual-image-selector-grade18-h4-n1-weight-row-shortcut.json',
    P06/'actual-image-selector-grade14-h2-n1-weight-row-independent-audit.json']
OUT=P06/'actual-image-curvature-fourform-grade10-h4-five-row-necessary-gate.json'
ROWS=((54817,26898),(5864,27070),(27031,5739),(6169,5739),(46241,27058))


def sha(p:Path)->str:return hashlib.sha256(p.read_bytes()).hexdigest()


def det(matrix:list[list[int]])->int:
    n=len(matrix);a=[[Fraction(x) for x in row] for row in matrix];d=Fraction(1)
    for i in range(n):
        pivot=next((j for j in range(i,n) if a[j][i]),None)
        assert pivot is not None
        if pivot!=i:a[i],a[pivot]=a[pivot],a[i];d=-d
        z=a[i][i];d*=z
        for j in range(i+1,n):
            c=a[j][i]/z;a[j]=[x-c*y for x,y in zip(a[j],a[i])]
    assert d.denominator==1
    return d.numerator


def main()->None:
    sources,target,h0,h2=[json.loads(p.read_text()) for p in (SOURCES,TARGET,H0,H2)]
    n3=[json.loads(p.read_text()) for p in N3]
    n1=[json.loads(p.read_text()) for p in N1]
    assert all(x['passed'] for x in (sources,target,h0,h2,*n3,*n1))
    assert sources['exact_actual_first_h4_source_multiplicity']==11
    names=target['source_names'];assert names==[e['name'] for e in sources['entries']]
    rows=[]
    for pair in ROWS:
        row=next(e for e in target['rows'] if (e['input'],e['output'])==pair)
        rows.append([row['source_values'][name] for name in names])
    minor=det([row[:5] for row in rows])
    assert minor==8550332042477398655659133134985672785920000000000
    n3counts=[1197,2447,2447,4791,13602]
    for pair,receipt in zip(ROWS,n3):
        selected=[e for e in receipt['entries'] if
                  (e.get('unit_input_output')==list(pair) or
                   (e.get('unit_input')==pair[0] and e.get('unit_output')==pair[1]))
                  and 'sector' in e]
        assert len(selected)==5
        assert all(e.get('all_rows_zero',e.get('first_nonzero_raw_weight_basis') is None)
                   for e in selected)
        counts=[e.get('raw_target_weight_columns',e.get('target_weight_columns_scanned_until_first_hit'))
                for e in selected]
        assert counts==n3counts,(pair,counts)
    for pair in ROWS[:3]:
        entries=[e for e in n1[0]['entries'] if e.get('unit_input')==pair[0]
                 and e.get('unit_output')==pair[1] and 'sector' in e]
        assert len(entries)==5 and all(e['first_nonzero_raw_weight_basis'] is None for e in entries)
    for pair in ROWS[3:]:
        e=next(e for e in n1[1]['rows'] if (e['input'],e['output'])==pair)
        assert e['raw_weight_counts']==[24,63,63,135,351]
    report={'schema':'p06-grade10-h4-five-row-necessary-gate-v1','passed':True,
            'actual_h4_source_names':names,
            'selected_rows':[{'input':p[0],'output':p[1],
                              'eleven_source_target_values':row,
                              'ambient_N3_raw_type768_columns_zero':24484,
                              'ambient_N1_raw_type768_columns_zero':636}
                             for p,row in zip(ROWS,rows)],
            'first_five_source_columns_minor':minor,
            'raw_target_rank_on_eleven_source_h4_span':5,
            'ambient_h3_correction':'N3,j0 plus s*N1,j1, both full raw type768 weight bases zero on every selected row.',
            'no_complete_C_sigma_kernel_claim':True,
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in
                (SOURCES,TARGET,H0,H2,*N3,*N1)},
            'scope':'Five independent necessary h4 linear relations on eleven actual first-height source coordinates, after prior h0/h2 exclusions. Complete grade10 C_sigma kernel, later heights and full family selector remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),minor)


if __name__=='__main__':main()
