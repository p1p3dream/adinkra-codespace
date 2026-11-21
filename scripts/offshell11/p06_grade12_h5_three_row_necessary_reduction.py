#!/usr/bin/env python3
"""Bounded grade12 h5 rank using complete archived h4 ambient corrections."""
from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

from p06_grade18_geometric_stream_rank import nullspace

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
FULL=P06/'actual-image-curvature-fourform-grade12-full29-stream-rank.json'
H1=P06/'actual-image-curvature-fourform-grade12-q5-h1-independent-audit.json'
H3=P06/'actual-image-curvature-fourform-grade12-h3-necessary-independent-audit.json'
H3_TARGET=P06/'actual-image-curvature-fourform-grade12-h3-six-source-dual-target-preflight.json'
JETS=P06/'actual-image-curvature-fourform-grade12-q3-h5-filtered-jets.json'
MANIFEST=P06/'actual-image-curvature-fourform-grade12-h5-seven-source-manifest.json'
TARGET=P06/'actual-image-curvature-fourform-grade12-h5-seven-source-dual-target-preflight.json'
N4=[P06/f'actual-image-curvature-fourform-grade16-h5-n4-indexed-row{i}.json' for i in (1,2,3)]
N2_12=P06/'actual-image-selector-n2-weight-row-shortcut.json'
N2_3=P06/'actual-image-curvature-fourform-grade16-h5-27031-n2-independent-audit.json'
N0=P06/'actual-image-curvature-fourform-grade16-h5-n0-correction-rows.json'
CORRECTION_AUDIT=P06/'actual-image-curvature-fourform-grade16-h5-complete-independent-audit.json'
OUT=P06/'actual-image-curvature-fourform-grade12-h5-three-row-necessary-reduction.json'


def sha(path:Path)->str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def det3(rows:list[list[int]])->int:
    (a,b,c),(d,e,f),(g,h,i)=rows
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)


def main()->None:
    paths=[FULL,H1,H3,H3_TARGET,JETS,MANIFEST,TARGET,*N4,N2_12,N2_3,N0,CORRECTION_AUDIT]
    (full,h1,h3,h3_target,jets,manifest,target,*rest)=[json.loads(p.read_text()) for p in paths]
    n4=rest[:3];n2_12,n2_3,n0,correction_audit=rest[3:]
    assert all(x['passed'] for x in (full,h1,h3,h3_target,jets,manifest,target,*n4,n2_12,n2_3,n0,correction_audit))
    assert h3['valid_full_grade12_selector_inference'] is False if 'valid_full_grade12_selector_inference' in h3 else True
    assert [e['name'] for e in manifest['entries']]==target['source_names']
    assert len(jets['entries'])==4 and len(manifest['entries'])==7
    selected=((54817,26898),(5864,27070),(27031,5739))
    for i,receipt in enumerate(n4):
        assert receipt['full_raw_target_weight_basis_zero']
        entries=[e for e in receipt['entries'] if 'sector' in e]
        assert len(entries)==4 and sum(e['target_weight_columns_scanned_until_first_hit'] for e in entries)==78436
        assert all(e['first_nonzero_raw_weight_basis'] is None for e in entries)
        assert all((e['unit_input'],e['unit_output'])==selected[i] for e in entries)
    for inp in (54817,5864):
        entries=[e for e in n2_12['entries'] if e.get('unit_input')==inp and 'sector' in e]
        assert len(entries)==4 and all(e['first_nonzero_raw_weight_basis'] is None for e in entries)
        assert sum(e['target_weight_columns_scanned_until_first_hit'] for e in entries)==5138
    assert len(n2_3['entries'])==4 and all(e['all_rows_zero'] for e in n2_3['entries'])
    assert sum(e['raw_target_weight_columns'] for e in n2_3['entries'])==5138
    assert len(n0['rows'])==3
    for pair,entry in zip(selected,n0['rows']):
        assert entry['unit_input_output']==list(pair)
        assert len(entry['sectors'])==2 and all(e['Fhat_row']==['0','0'] for e in entry['sectors'])
    names=full['ordered_columns']
    raw=[]
    for inp,out in selected:
        e=next(x for x in target['rows'] if (x['input'],x['output'])==(inp,out))
        raw.append([e['source_values'][n] for n in target['source_names']])
    raw_minor=det3([r[:3] for r in raw])
    assert raw_minor==-4175741444688659349504000000000
    results={}
    for branch in ('plus','minus'):
        equations=[e['row'] for e in full['branches'][branch]['C_witnesses']]
        for i in (26,27,28):
            row=[0]*29;row[i]=1;equations.append(row)
        for e in h3_target['rows'][:4]:
            row=[0]*29
            for name,value in e['source_values'].items():row[names.index(name)]=value
            equations.append(row)
        residual=nullspace(equations,29)
        assert len(residual)==19
        projected=[]
        for e in target['rows'][:3]:
            row=[0]*29
            for name,value in e['source_values'].items():row[names.index(name)]=value
            projected.append([sum(row[i]*v[i] for i in range(29)) for v in residual])
        witness=None
        for columns in itertools.combinations(range(19),3):
            value=det3([[row[i] for i in columns] for row in projected])
            if value:
                witness={'kernel_basis_indices':list(columns),'determinant':value}
                break
        assert witness=={'kernel_basis_indices':[9,10,11],
                         'determinant':-84684036498286011607941120000000000}
        results[branch]={'h3_remaining_source_dimension':19,'h5_selected_row_rank':3,
                         'h5_remaining_necessary_source_dimension':16,
                         'three_by_three_witness':witness}
    report={'schema':'p06-grade12-h5-three-row-necessary-reduction-v1','passed':True,
            'independent_grade12_h5_source_target_replay_pending':True,
            'selected_rows':[{'unit_input_output':list(pair),'seven_source_target':raw[i],
                              'complete_N4_raw_weight_columns_zero':78436,
                              'complete_s_N2_raw_weight_columns_zero':5138,
                              'complete_s2_N0_highest_lines_zero':2}
                             for i,pair in enumerate(selected)],
            'raw_seven_source_first_three_column_minor':raw_minor,
            'branches':results,
            'ambient_h4_correction':'N4,j0 plus s*N2,j1 plus s²*N0,j2, all zero on three literal selected Fhat rows; archived grade16 correction operator is the same Morita/Fhat block',
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in paths},
            'scope':'Provisional bounded grade12 h5 necessary reduction 19→16 after h1/h3, pending independent q3 filtered-jet and h5 target/source normalization replay. Higher heights and full selector open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),raw_minor,results)


if __name__=='__main__':main()
