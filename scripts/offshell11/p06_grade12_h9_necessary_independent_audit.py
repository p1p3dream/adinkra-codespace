#!/usr/bin/env python3
"""Independent exact grade12 h9 two-row necessary reduction binder."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade12_h5_necessary_independent_audit import nullspace
from p06_grade12_h7_necessary_independent_audit import image_matrix, lift_vectors

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
PRIMARY = P06 / 'actual-image-curvature-fourform-grade12-h9-two-row-necessary-reduction.json'
FULL = P06 / 'actual-image-curvature-fourform-grade12-full29-stream-rank.json'
H3 = P06 / 'actual-image-curvature-fourform-grade12-h3-hook-target-independent-audit.json'
H5 = P06 / 'actual-image-curvature-fourform-grade12-h5-target-independent-audit.json'
H7 = P06 / 'actual-image-curvature-fourform-grade12-h7-target-independent-audit.json'
H9 = P06 / 'actual-image-curvature-fourform-grade12-h9-fourteen-target-independent-audit.json'
N8A = P06 / 'actual-image-curvature-fourform-grade12-h9-n8-row1-independent-audit.json'
N8B = P06 / 'actual-image-curvature-fourform-grade12-h9-n8-row2-independent-audit.json'
CA = P06 / 'actual-image-curvature-fourform-grade12-h9-n8-row1-control-independent-audit.json'
CB = P06 / 'actual-image-curvature-fourform-grade12-h9-n8-row2-control-independent-audit.json'
LOWER = P06 / 'actual-image-curvature-fourform-grade16-h7-complete-independent-audit.json'
OUT = P06 / 'actual-image-curvature-fourform-grade12-h9-necessary-independent-audit.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    paths = (PRIMARY, FULL, H3, H5, H7, H9, N8A, N8B, CA, CB, LOWER)
    primary, full, h3, h5, h7, h9, n8a, n8b, ca, cb, lower = [
        json.loads(path.read_text()) for path in paths]
    assert all(x['passed'] for x in (primary, full, h3, h5, h7, h9, n8a,
                                     n8b, ca, cb, lower))
    assert n8a['input_sha256'][
        'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade12-h9-n8-indexed-row1.json'] == primary['input_sha256'][
        'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade12-h9-n8-indexed-row1.json']
    assert n8b['input_sha256'][
        'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade12-h9-n8-indexed-row2.json'] == primary['input_sha256'][
        'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade12-h9-n8-indexed-row2.json']
    assert n8a['entries'] and n8b['entries']
    expected_counts = [91345, 174762, 91345, 174762]
    for audit in (n8a, n8b):
        assert [entry['raw_target_weight_columns'] for entry in audit['entries']] == expected_counts
        assert all(entry['all_rows_zero'] for entry in audit['entries'])
    assert [ca['normalized_imaginary_delta'], cb['normalized_imaginary_delta']] == [5280, 2640]
    assert lower['complete_ambient_N6_raw_weight_row_zero_both']
    rows = [(row['input'], row['output']) for row in h9['rows']]
    assert rows == [(54817, 26898), (27031, 5739)]
    assert rows == [tuple(row) for row in primary['selected_rows']]
    names = full['ordered_columns']
    branches = {}
    for branch in ('plus', 'minus'):
        kernel = full['branches'][branch]['C_integer_kernel_basis']
        assert len(kernel) == 26
        after_h1 = [vector for vector in kernel if vector[-3:] == [0, 0, 0]]
        assert len(after_h1) == 23
        after_h3 = lift_vectors(after_h1, nullspace(image_matrix(h3['rows'], names, after_h1)))
        assert len(after_h3) == 19
        after_h5 = lift_vectors(after_h3, nullspace(image_matrix(h5['rows'], names, after_h3)))
        assert len(after_h5) == 16
        after_h7 = lift_vectors(after_h5, nullspace(image_matrix(h7['rows'][:2], names, after_h5)))
        assert len(after_h7) == 14
        projected = image_matrix(h9['rows'], names, after_h7)
        minor = projected[0][0] * projected[1][1] - projected[0][1] * projected[1][0]
        assert minor == -424829308377445171200000
        after_h9 = lift_vectors(after_h7, nullspace(projected))
        assert len(after_h9) == 12
        branches[branch] = {'post_h7_dimension': 14,
                            'h9_row_rank': 2,
                            'necessary_dimension_after_h9': 12,
                            'independent_basis_minor': str(minor)}
    report = {
        'schema': 'p06-grade12-h9-necessary-independent-audit-v1',
        'passed': True,
        'primary_sha256': sha(PRIMARY),
        'branches': branches,
        'ambient_h8_correction': 'N8+sN6+s²N4+s³N2+s⁴N0. Both complete N8 raw type768 rows independently zero; the lower s-multiple is the sealed grade16 h7 h6 correction on identical literal rows.',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in paths},
        'scope': 'Scoped necessary grade12 strict regular-G4 common-parameter source reduction 14→12 at h9, both branches. All14 raw target columns, both complete ambient N8 weight rows, mutation controls and reused lower correction audited independently. Higher heights and full selector remain open.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
