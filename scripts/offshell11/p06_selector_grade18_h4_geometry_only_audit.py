#!/usr/bin/env python3
"""Extract and independently recompute valid grade18 h4 geometric target minor."""
import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
OLD=BASE/'actual-image-curvature-fourform-grade18-h4-full-w1-w3-row-independent-audit.json'
PREFLIGHT=BASE/'actual-image-curvature-fourform-grade18-geometric-h4-preflight.json'
JETS=BASE/'actual-image-curvature-fourform-grade18-geometric-common-parameter-jets.json'
OUT=BASE/'actual-image-curvature-fourform-grade18-h4-geometry-only-independent-audit.json'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    old=json.loads(OLD.read_text());pre=json.loads(PREFLIGHT.read_text());jets=json.loads(JETS.read_text())
    assert old['raw_unit_fock_row_arithmetic_passed'] and not old['valid_selector_inference']
    assert pre['passed'] and jets['passed']
    rows=old['rows'];A=[x['geometric'] for x in rows]
    assert [(x['input'],x['output']) for x in rows]==[(54817,26898),(5864,27070),(27031,5739)]
    assert A[:2]==[pre['canary_rows']['54817_to_26898'],pre['canary_rows']['5864_to_27070']]
    det=(A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])
        -A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])
        +A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0]))
    assert det==450475082463609744865099776000
    assert det==old['geometric_three_by_three_determinant']
    receipt={'schema':'p06-selector-grade18-h4-geometry-only-independent-audit-v1',
             'passed':True,'common_parameter':"A'=w1 wedge(v2 wedge v3 wedge v4)",
             'unit_input_output_rows':[[x['input'],x['output']] for x in rows],
             'geometric_K0_K1_K2_matrix':A,
             'exact_determinant':det,
             'scope':'Only the corrected common-parameter geometric K0/K1/K2 right-Q Fhat target rows and exact determinant. The old W1/W3 correction computations in the historical input receipt are invalid due split/unit frame mismatch and are explicitly not used here.',
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (OLD,PREFLIGHT,JETS)}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),det)
if __name__=='__main__':main()
