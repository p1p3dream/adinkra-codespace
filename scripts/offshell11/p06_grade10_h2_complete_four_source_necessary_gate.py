#!/usr/bin/env python3
"""Corrected four-channel grade10 height-two necessary selector gate."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
HEIGHT=P06/'actual-image-curvature-fourform-grade10-h0-h2-exact-height-correction-v2.json'
HEIGHT_AUDIT=P06/'actual-image-curvature-fourform-grade10-h0-h2-exact-height-correction-independent-audit.json'
H0=P06/'actual-image-curvature-fourform-grade10-h0-exact-height-rebound-gate-v2.json'
TARGET=P06/'actual-image-curvature-fourform-grade10-h2-complete-four-source-dual-target.json'
N1_FIRST=P06/'actual-image-selector-grade18-h4-n1-weight-row-shortcut.json'
N1_OTHER=P06/'actual-image-selector-grade14-h2-n1-weight-row-independent-audit.json'
OUT=P06/'actual-image-curvature-fourform-grade10-h2-complete-four-source-necessary-gate-v2.json'
SELECTED=((54817,26898),(6169,5739),(46241,27058),(32389,28566))


def sha(p:Path)->str:return hashlib.sha256(p.read_bytes()).hexdigest()


def determinant(rows:list[list[int]])->int:
    m=[[Fraction(x) for x in row] for row in rows]
    value=Fraction(1)
    for i in range(4):
        pivot=next((j for j in range(i,4) if m[j][i]),None)
        assert pivot is not None
        if pivot!=i:m[i],m[pivot]=m[pivot],m[i];value=-value
        scale=m[i][i];value*=scale
        for j in range(i+1,4):
            c=m[j][i]/scale
            m[j]=[x-c*y for x,y in zip(m[j],m[i])]
    assert value.denominator==1
    return value.numerator


def main()->None:
    height,height_audit,h0,target,first,other=[json.loads(p.read_text()) for p in
        (HEIGHT,HEIGHT_AUDIT,H0,TARGET,N1_FIRST,N1_OTHER)]
    assert all(x['passed'] for x in (height,height_audit,h0,target,first,other))
    assert height['actual_h0_multiplicity']==1 and height['actual_h2_multiplicity']==4
    names=target['source_names']
    assert names==['q5-theta20-30010-copy1','q5-theta20-30010-copy2',
                   'q5-theta20-40100','q7-theta24-30010-s1']
    rows=[]
    for inp,out in SELECTED:
        entry=next(e for e in target['rows'] if (e['input'],e['output'])==(inp,out))
        rows.append([entry['source_values'][name] for name in names])
    assert rows==[[101376000,0,32313600,0],
                  [14256000,-4752000,5385600,0],
                  [237600000,-9504000,53856000,0],
                  [-121968000,-22176000,-50265600,198000]]
    det=determinant(rows)
    assert det==2247444237975552000000000000
    sectors=('44x44','44x84','84x44','84x84','128x128')
    first_rows=[e for e in first['entries'] if
                e.get('unit_input')==54817 and e.get('unit_output')==26898 and 'sector' in e]
    assert tuple(e['sector'] for e in first_rows)==sectors
    assert [e['target_weight_columns_scanned_until_first_hit'] for e in first_rows]==[24,63,63,135,351]
    assert all(e['first_nonzero_raw_weight_basis'] is None for e in first_rows)
    for pair in SELECTED[1:]:
        row=next(e for e in other['rows'] if (e['input'],e['output'])==pair)
        assert row['raw_weight_counts']==[24,63,63,135,351]
    report={
        'schema':'p06-grade10-h2-complete-four-source-necessary-gate-v2','passed':True,
        'common_parameter':"A'=w1 wedge B, B=v2 wedge v3 wedge v4, p=v1+s w1, i_p A'=B/2",
        'corrected_h0_necessary_gate_bound':sha(H0),
        'actual_h2_source_names':names,
        'selected_rows':[{'input':pair[0],'output':pair[1],
                          'four_source_target_values':row,
                          'ambient_N1_raw_type768_weight_columns_zero':636}
                         for pair,row in zip(SELECTED,rows)],
        'raw_target_determinant':det,
        'ambient_h1_correction':'N1,j0 only. Each selected row vanishes on all 636 raw type768 ambient weight columns, prior independent full scans.',
        'necessary_conclusion':'After the corrected h0 gate, all four actual h2 source coefficients vanish for every selector-compatible grade10 source on the common parameter.',
        'no_C_kernel_dimension_claim':True,
        'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in
            (HEIGHT,HEIGHT_AUDIT,H0,TARGET,N1_FIRST,N1_OTHER)},
        'scope':'Four height-two coefficient eliminations only. Complete grade10 C_sigma kernel and later heights remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),det)


if __name__=='__main__':main()
