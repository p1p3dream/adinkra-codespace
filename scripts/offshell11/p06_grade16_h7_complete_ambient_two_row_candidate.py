#!/usr/bin/env python3
"""Primary exact grade16 h7 two-row ambient-correction closure candidate."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
FULL=P06/'actual-image-curvature-fourform-grade16-full13-stream-rank.json'
H3=P06/'actual-image-curvature-fourform-grade16-h3-complete-ambient-three-row-rank.json'
H5=P06/'actual-image-curvature-fourform-grade16-h5-complete-ambient-three-row-rank.json'
TARGET=P06/'actual-image-curvature-fourform-grade16-h7-two-line-target-preflight.json'
N6=[P06/f'actual-image-curvature-fourform-grade16-h7-n6-indexed-row{i}.json' for i in (1,2)]
N6WEDGE=P06/'actual-image-selector-n6-radial-wedge-independent-audit.json'
N6CHAR=P06/'actual-image-curvature-fourform-grade16-h7-n6-weight-independent-audit.json'
N4=[P06/f'actual-image-curvature-fourform-grade16-h5-n4-indexed-row{i}.json' for i in (1,3)]
N2_FIRST=P06/'actual-image-selector-n2-weight-rows-independent-audit.json'
N2_THIRD=P06/'actual-image-curvature-fourform-grade16-h5-27031-n2-independent-audit.json'
N0=P06/'actual-image-curvature-fourform-grade16-h5-n0-correction-rows.json'
OUT=P06/'actual-image-curvature-fourform-grade16-h7-complete-ambient-two-row-candidate.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    inputs=(FULL,H3,H5,TARGET,*N6,N6WEDGE,N6CHAR,*N4,N2_FIRST,N2_THIRD,N0)
    docs={p:json.loads(p.read_text()) for p in inputs}
    assert all(d['passed'] for d in docs.values())
    assert docs[FULL]['complete_grade16_strict_regular_source_family']
    assert docs[N6CHAR]['n6_total_raw_columns_per_selected_row']==335372
    for pair,receipt in zip(((54817,26898),(27031,5739)),(docs[p] for p in N6)):
        assert receipt['full_raw_target_weight_basis_zero']
        rows=[e for e in receipt['entries'] if 'sector' in e]
        assert len(rows)==4
        assert [e['target_weight_columns_scanned_until_first_hit'] for e in rows]==[57415,110271,57415,110271]
        assert all(e['first_nonzero_raw_weight_basis'] is None for e in rows)
        assert (rows[0]['unit_input'],rows[0]['unit_output'])==pair
        assert receipt['entries'][-1]['unrestricted_physical_tensor_positive_control']['exact_row']!=['0','0']
    for p in N4:
        assert docs[p]['full_raw_target_weight_basis_zero']
    assert all(e['all_rows_zero'] for e in docs[N2_FIRST]['entries'] if e['unit_input_output']==[54817,26898])
    assert all(e['all_rows_zero'] for e in docs[N2_THIRD]['entries'])
    selected={(54817,26898),(27031,5739)}
    for row in docs[N0]['rows']:
        if tuple(row['unit_input_output']) in selected:
            assert all(e['Fhat_row']==['0','0'] for e in row['sectors'])
    branch_results={}
    for branch in ('plus','minus'):
        matrix=[row['residual_V1_V2_target'] for row in docs[TARGET]['residual_by_branch'][branch]['target_rows'][:2]]
        determinant=matrix[0][0]*matrix[1][1]-matrix[0][1]*matrix[1][0]
        assert determinant==({'plus':7029809299570744809599533056000,
                             'minus':6699623002957665229848182784000}[branch])
        source_basis=docs[FULL]['branch_results'][branch]['integer_kernel_basis']
        reduced=docs[H5]['branch_results'][branch]['kernel_basis_in_K0_to_K4']
        reconstructed=[[sum(coef*source_basis[i][col] for i,coef in enumerate(v))
                        for col in range(13)] for v in reduced]
        assert reconstructed==docs[TARGET]['residual_by_branch'][branch]['source_vectors_in_13_columns']
        branch_results[branch]={'target_matrix':matrix,'determinant':determinant,
                                'remaining_source_after_necessary_h7_rows':0}
    receipt={'schema':'p06-grade16-h7-complete-ambient-two-row-candidate-v1','passed':True,
             'promotion_pending_independent_N6_replay':True,
             'scope':'Primary exact selected-row grade16 strict homogeneous regular-G4 selector candidate. Source C kernel10, h1/h3/h5 reductions leave two geometric lines; h7 target rank2 while complete ambient h6=N6+s*N4+s²*N2+s³*N0 correction rows vanish. If independent N6 row replay validates the indexed scans, no nonzero source line in this fixed grade16 category passes this necessary physical-null selector. No mixed-grade, image-only, pole, changed-parent or off-shell inference.',
             'branch_results':branch_results,'N6_raw_weight_columns_per_row':335372,
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in inputs}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),branch_results)

if __name__=='__main__':main()
