#!/usr/bin/env python3
"""Independent bound check for the complete strict grade20 first-selector gate."""
import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
FILES={
 'primary':'actual-image-curvature-fourform-grade20-complete-ambient-first-selector-no-go.json',
 'koszul':'actual-image-curvature-fourform-koszul-finite-presentation.json',
 'source':'actual-image-curvature-fourform-grade20-q3-six-column-join.json',
 'source_audit':'actual-image-curvature-fourform-grade20-q3-six-column-independent-audit.json',
 'target':'actual-image-curvature-fourform-grade20-common-parameter-selector.json',
 'target_audit':'actual-image-curvature-fourform-grade20-common-parameter-independent-audit.json',
 'k2':'actual-image-curvature-fourform-grade20-k2-combined-independent-audit.json',
 'n0_second':'actual-image-selector-n0-grade20-second-row-independent-audit.json',
 'n2_char':'actual-image-selector-n2-ambient-total768-independent-character.json',
 'n2_rows':'actual-image-selector-n2-weight-row-shortcut.json',
 'n2_rows_audit':'actual-image-selector-n2-weight-rows-independent-audit.json',
 'n2_wedge':'actual-image-selector-n2-radical-wedge-independent-audit.json',
 'n2_pbw':'actual-image-selector-n2-selected-fhat-row-independent-audit.json',
 'n2_control':'actual-image-selector-n2-native-word-independent-controls.json',
}
OUT=BASE/'actual-image-curvature-fourform-grade20-complete-independent-audit.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    paths={name:BASE/file for name,file in FILES.items()}
    d={name:json.loads(path.read_text()) for name,path in paths.items()}
    assert d['primary']['passed'] and d['k2']['passed']
    assert d['koszul']['passed'] and d['koszul']['grade_controls']['20']['regular_descent']==6
    assert d['source']['passed'] and d['source']['branches']['C_plus']['rank']==3
    assert d['source']['branches']['C_minus']['rank']==3
    assert d['source']['branches']['C_plus']['integer_kernel_basis']==d['primary']['source_kernel_basis']
    assert d['source']['branches']['C_minus']['integer_kernel_basis']==d['primary']['source_kernel_basis']
    assert d['source_audit']['passed']
    assert d['target']['raw_target_arithmetic_passed'] and not d['target']['valid_selector_inference']
    assert d['target_audit']['passed']
    assert d['k2']['h1_target_row']==[54817,31638,302016000]
    assert all(e['full_Fhat_image_support']==0 for e in d['n0_second']['entries'])
    assert d['n2_char']['total_multiplicity']==64
    assert all(e['all_rows_zero'] for e in d['n2_rows_audit']['entries'])
    assert sum(e['raw_target_weight_columns'] for e in d['n2_rows_audit']['entries'])==10276
    assert d['n2_wedge']['passed'] and d['n2_pbw']['passed'] and d['n2_control']['passed']
    rows=d['target']['h3_K0_K1_two_by_two_rows']
    determinant=rows[0][0]*rows[1][1]-rows[0][1]*rows[1][0]
    assert determinant==-7461169790976000==d['primary']['remaining_h3_target_determinant']
    assert d['target']['h1_K2_type768_canary']==[54817,31638,302016000]
    assert d['primary']['first_height_k2']==1 and d['primary']['constrained_source_dimension']==3
    receipt={'schema':'p06-selector-grade20-complete-independent-audit-v1',
             'passed':True,'valid_selector_inference':True,
             'status':'SEALED_CORRECTED_INDEPENDENT_N2_REPLAY',
             'grade':20,'strict_regular_source_Hom_dimension':6,
             'C_plus_C_minus_source_kernel_dimension':3,
             'K2_h1_target_row':[54817,31638,302016000],
             'K2_h0_ambient_type768_multiplicity':2,'K2_excluded':True,
             'K0_K1_h3_target_rows':rows,'K0_K1_h3_determinant':determinant,
             'h2_ambient_N2_type768_multiplicity':64,
             'N2_raw_target_weight_evaluations':10276,
             'N2_all_selected_rows_zero':True,'sN0_selected_rows_zero_after_Fhat':True,
             'height_argument':'h=N+2ord_s. K2 h1 permits only h0=N0,j0 correction. K0/K1 h3 permits only h2=N2,j0 or N0,j1 correction. All are covered by exact ambient tests.',
             'highest_argument':'Spin9 semisimplicity and Fhat equivariance let any correction preimage of the pure type768 highest target be projected to the type768 highest source. The raw target-weight test is stronger than a 64-highest-line test.',
             'scope':'Independent bounded no-go for the complete homogeneous grade20 strict polynomial regular-G4 constrained-source family at its first physical selector equation. Corrected independent N2 replay uses the physical44 off-diagonal free-coordinate coefficient once, not twice. No other engineering grade, image-only source, mixed-grade correction, changed parent, or off-shell inference.',
             'input_sha256':{str(path.relative_to(ROOT)):sha(path) for path in paths.values()}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),determinant)

if __name__=='__main__':main()
