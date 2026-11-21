#!/usr/bin/env python3
"""Exact grade12 h3 necessary rank after the independently closed h1 gate."""
from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

import p06_grade16_q4_h1_selector_gate as old_gate
import p06_grade24_h3_f1_probe as fock
import p06_selector_split_to_unit_fock_adapter as rotor_api
import vector_grade14_transverse_scalar_coordinate_charge_dual as join_api

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
FULL=P06/'actual-image-curvature-fourform-grade12-full29-stream-rank.json'
H1=P06/'actual-image-curvature-fourform-grade12-q5-h1-selector-gate.json'
H1_AUDIT=P06/'actual-image-curvature-fourform-grade12-q5-h1-independent-audit.json'
JETS=P06/'actual-image-curvature-fourform-grade12-h3-hook-filtered-jets.json'
TARGET=P06/'actual-image-curvature-fourform-grade12-h3-six-source-dual-target-preflight.json'
N2_54817=P06/'actual-image-selector-n2-weight-row-shortcut.json'
N2_6169=P06/'actual-image-curvature-fourform-grade16-h3-6169-n2-row-screen.json'
N2_NEW=P06/'actual-image-curvature-fourform-grade12-h3-n2-new-rows-screen.json'
N0=P06/'actual-image-selector-n0-total768-highest-physical-sources.json'
HIGHEST=P06/'actual-image-curvature-fourform-grade22-h2-type768-highest-independent-audit.json'
OUT=P06/'actual-image-curvature-fourform-grade12-h3-four-row-necessary-reduction.json'


def sha(path:Path)->str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def det(rows:list[list[int]])->int:
    if len(rows)==1:return rows[0][0]
    return sum((-1)**j*rows[0][j]*det([r[:j]+r[j+1:] for r in rows[1:]]) for j in range(len(rows)))


def raw_zero(receipt:dict,inp:int)->int:
    entries=[e for e in receipt['entries'] if e.get('unit_input')==inp and 'sector' in e]
    assert len(entries)==4
    assert all(e['first_nonzero_raw_weight_basis'] is None for e in entries)
    count=sum(e['target_weight_columns_scanned_until_first_hit'] for e in entries)
    assert count==5138
    return count


def main()->None:
    sources=[FULL,H1,H1_AUDIT,JETS,TARGET,N2_54817,N2_6169,N2_NEW,N0,HIGHEST]
    full,h1,h1_audit,jets,target,n2_a,n2_b,n2_new,n0,highest=[json.loads(p.read_text()) for p in sources]
    assert all(x['passed'] for x in (full,h1,h1_audit,jets,target,n2_a,n2_b,n2_new,n0,highest))
    assert len(jets['entries'])==6 and len(target['source_names'])==6
    assert target['source_names']==[e['name'] for e in jets['entries']]
    assert len(full['ordered_columns'])==29 and h1['necessary_selector_source_dimension_after_h1']==23
    selected=((54817,26898),(6169,5739),(46241,45673),(32389,28566))
    target_rows=[]
    for inp,out in selected:
        entry=next(e for e in target['rows'] if (e['input'],e['output'])==(inp,out))
        target_rows.append([entry['source_values'][n] for n in target['source_names']])
    raw_minor=det([row[:4] for row in target_rows])
    assert raw_minor==60633702428193716082573312000000
    n2_counts={54817:raw_zero(n2_a,54817),6169:raw_zero(n2_b,6169),
               46241:raw_zero(n2_new,46241),32389:raw_zero(n2_new,32389)}
    h=rotor_api.load_h();_,join=join_api.read_join()
    pbw=fock.load_pbw();inverse={state:i for i,state in enumerate(pbw[0])}
    n0_rows=[]
    for inp,out in selected:
        row=[]
        for item in n0['entries']:
            value,split_n,unit_n=old_gate.correction_row(item['typed_free_records'],inp,out,h,join,pbw,inverse)
            assert value==[0,0]
            row.append({'sector':item['sector'],'Fhat_row':value,
                        'split_ket_support':split_n,'unit_ket_support':unit_n})
        n0_rows.append(row)
    source_indices=[full['ordered_columns'].index(n) for n in target['source_names']]
    branch_results={}
    for branch in ('plus','minus'):
        kernel=full['branches'][branch]['C_integer_kernel_basis']
        residual=[v for v in kernel if not any(v[-3:])]
        assert len(kernel)==26 and len(residual)==23
        assert all(v[-3:]==[0,0,0] for v in residual)
        selected_matrix=[[sum(row[j]*v[source_indices[j]] for j in range(6))
                          for v in residual] for row in target_rows]
        witness=None
        for columns in itertools.combinations(range(23),4):
            value=det([[row[i] for i in columns] for row in selected_matrix])
            if value:
                witness={'kernel_basis_indices':list(columns),'determinant':value}
                break
        assert witness is not None
        assert witness['kernel_basis_indices']==[13,17,18,20]
        assert witness['determinant']==-1652947840509509055283200000000000
        branch_results[branch]={'h1_remaining_source_dimension':23,
                                'h3_selected_row_rank':4,
                                'h3_remaining_necessary_source_dimension':19,
                                'four_by_four_witness':witness}
    receipt={'schema':'p06-grade12-h3-four-row-necessary-reduction-v1','passed':True,
             'independent_h3_replay_pending':True,
             'common_parameter':jets['common_parameter'],
             'operator_order':'graded right radical Q, then source T, then left Fhat on target; correction Fhat C has no right Q',
             'first_h3_source_columns':target['source_names'],
             'selected_rows':[{'unit_input_output':list(pair),
                               'six_source_target':target_rows[i],
                               'N2_raw_type768_weight_columns_zero':n2_counts[pair[0]],
                               's_N0_two_highest_corrections':n0_rows[i]}
                              for i,pair in enumerate(selected)],
             'six_source_target_four_by_four_minor_first_four_columns':raw_minor,
             'branches':branch_results,
             'ambient_h2_correction':'N2,j0 plus s*N0,j1; complete N2 raw target-weight source rows and two N0 highest lines vanish on all four selected rows',
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in sources+[fock.PBW,join_api.JOIN]},
             'scope':'Necessary grade12 h3 selected-row reduction on complete strict regular source family, after h1. The 23D source kernel is reduced at most to 19D in both branches, conditional on independent replay. Higher heights and full selector remain open.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),raw_minor,branch_results)


if __name__=='__main__':main()
