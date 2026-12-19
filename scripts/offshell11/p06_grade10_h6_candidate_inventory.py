#!/usr/bin/env python3
"""Enumerate every grade-ten corrected generic first-height-six source line."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
FORMULA = P06 / 'actual-image-curvature-fourform-grade10-height-formula-v3.json'
FORMULA_AUDIT = P06 / 'actual-image-curvature-fourform-grade10-height-formula-v3-independent-audit.json'
G14 = P06 / 'actual-image-curvature-fourform-grade14-q3-h4-filtered-jets.json'
G14_AUDIT = P06 / 'actual-image-curvature-fourform-grade14-q3-h4-filtered-independent-audit.json'
G18 = P06 / 'actual-image-curvature-fourform-grade18-q3-20100-longitudinal.json'
OUT = P06 / 'actual-image-curvature-fourform-grade10-h6-candidate-inventory.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    paths = [FORMULA, FORMULA_AUDIT, G14, G14_AUDIT, G18]
    formula, audit, g14, g14_audit, g18 = [json.loads(path.read_text()) for path in paths]
    assert all(x['passed'] for x in (formula, audit, g14, g14_audit, g18))
    rows = [row for row in formula['rows'] if row['corrected_generic_first_height'] == 6]
    assert sum(row['multiplicity'] for row in rows) == 7
    expected = [(3, 0, 16, '10010', 1, 6), (3, 0, 16, '20100', 3, 6),
                (5, 1, 20, '20100', 2, 4), (7, 2, 24, '20100', 1, 2)]
    got = [(r['q'], r['s_power'], r['theta'], r['irrep'], r['multiplicity'],
            r['first_allowed_radical_degree']) for r in rows]
    assert got == expected, got
    report = {
        'schema': 'p06-grade10-h6-candidate-inventory-v1',
        'passed': True,
        'candidate_dimension_upper_bound': 7,
        'candidate_groups': [
            {'q': r['q'], 's_power': r['s_power'], 'theta_degree': r['theta'],
             'spin11_type': r['irrep'], 'multiplicity': r['multiplicity'],
             'first_radical_degree': r['first_allowed_radical_degree'],
             'formal_degree': 32-r['theta'], 'height': 6}
            for r in rows],
        'primitive_q3_source_typing_pending': 4,
        's_dressed_prior_source_jet_evidence': ['grade14 q3 h4', 'grade18 q3 h2'],
        'ambient_preimage_height_five': 'N5+s*N3+s^2*N1',
        'N5_raw_type768_weight_columns_per_selected_row': 186679,
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in paths},
        'scope': 'Complete corrected generic upper bound seven for first-h6 source channels. The four primitive q3 theta16 actual split jets and a complete h6 target/correction rank are not yet established. No selector inference.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
