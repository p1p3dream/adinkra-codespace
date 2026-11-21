#!/usr/bin/env python3
"""Bind the complete grade-ten h4 source provenance to its selected-row gate."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
NAMES = [
    'actual-image-curvature-fourform-grade10-height-formula-v3.json',
    'actual-image-curvature-fourform-grade10-height-formula-v3-independent-audit.json',
    'actual-image-curvature-fourform-grade10-q4-theta18-20010-copies.json',
    'actual-image-curvature-fourform-grade10-q4-theta18-20010-source-independent-audit.json',
    'actual-image-curvature-fourform-grade10-q4-theta18-30100-copies.json',
    'actual-image-curvature-fourform-grade10-q4-theta18-30100-source-independent-audit.json',
    'actual-image-curvature-fourform-grade10-h4-eleven-source-inventory.json',
    'actual-image-curvature-fourform-grade10-h4-eleven-source-dual-target-preflight.json',
    'actual-image-curvature-fourform-grade10-h4-five-row-necessary-gate.json',
    'actual-image-curvature-fourform-grade10-h4-five-row-independent-audit.json',
]
OUT = P06 / 'actual-image-curvature-fourform-grade10-h4-five-row-combined-binder-v2.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def determinant(a: list[list[int]]) -> int:
    a = [[Fraction(v) for v in row] for row in a]
    answer = Fraction(1)
    for col in range(len(a)):
        pivot = next(i for i in range(col, len(a)) if a[i][col])
        if pivot != col:
            a[pivot], a[col] = a[col], a[pivot]
            answer = -answer
        value = a[col][col]
        answer *= value
        for i in range(col + 1, len(a)):
            factor = a[i][col] / value
            a[i] = [x - factor * y for x, y in zip(a[i], a[col])]
    assert answer.denominator == 1
    return answer.numerator


def main() -> None:
    paths = [P06 / name for name in NAMES]
    data = [json.loads(path.read_text()) for path in paths]
    assert all(item['passed'] for item in data)
    formula, formula_audit, two_copies, two_audit, other_copies, other_audit, inventory, target, gate, row_audit = data
    assert formula_audit['source_dimension'] == 38
    assert inventory['exact_actual_first_h4_source_multiplicity'] == 11
    assert [e['name'] for e in inventory['entries']] == gate['actual_h4_source_names']
    assert len(two_audit['entries']) == 4 and len(other_audit['entries']) == 2
    assert row_audit['source_channels'] == 11 and row_audit['target_rank'] == 5
    rows = [row['eleven_source_target_values'] for row in gate['selected_rows']]
    assert len(rows) == 5 and all(len(row) == 11 for row in rows)
    assert [row['values'] for row in row_audit['selected_rows']] == rows
    minor = determinant([row[:5] for row in rows])
    assert minor == gate['first_five_source_columns_minor'] == row_audit['first_five_minor']
    assert minor == 8550332042477398655659133134985672785920000000000
    assert all(row['ambient_N3_raw_type768_columns_zero'] == 24484 and
               row['ambient_N1_raw_type768_columns_zero'] == 636
               for row in gate['selected_rows'])
    report = {
        'schema': 'p06-grade10-h4-five-row-combined-binder-v2',
        'passed': True,
        'complete_abstract_source_dimension': 38,
        'prior_h0_h2_excluded_coordinates': 5,
        'actual_h4_first_height_coordinates': 11,
        'independent_h4_linear_relations': 5,
        'five_row_minor': minor,
        'ambient_h3_correction': 'N3+s*N1; 24484+636 raw type768 weight columns zero on each selected row.',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in paths},
        'scope': 'Five necessary h4 relations on the complete eleven-channel first-h4 source span after prior h0/h2 coefficient exclusions. This is not a C_sigma kernel dimension, full grade-ten selector verdict, or mixed-grade/off-shell claim.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
