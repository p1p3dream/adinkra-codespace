#!/usr/bin/env python3
"""Triangular surjectivity of the first-s target degree-four/five bands."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
K4 = BASE / 'hook429_k3_k4_first_symbol_lift_v1.json'
NULL = BASE / 'hook429_k4_k5_cokernel_adjusted_lift_v1.json'
K5 = BASE / 'hook429_k3_k5_second_symbol_lift_v1.json'
LOWER = BASE / 'hook429_k3_k4_first_s_two_band_repair_v2.json'
K6 = BASE / 'hook429_k3_k6_full_symbol_lift_v1.json'
K7 = BASE / 'hook429_k3_k7_full_symbol_lift_v1.json'
OUT = BASE / 'hook429_k3_first_s_degree45_surjectivity_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    paths = (K4, NULL, K5, LOWER, K6, K7)
    k4, null, k5, lower, k6, k7 = [json.loads(p.read_text()) for p in paths]
    assert all(x['passed'] for x in (k4, null, k5, lower, k6, k7))
    assert k4['degree4_active_matrix_shape'] == [32, 57]
    assert k4['degree4_active_exact_rank'] == 32
    assert k5['degree5_active_matrix_shape'] == [38, 71]
    assert k5['degree5_active_exact_rank'] == 37
    assert k5['degree5_active_cokernel'] == [[6, 21], [7, 11]]
    assert null['restricted_degree4_active_shape'] == [32, 31]
    assert null['restricted_degree4_active_rank'] == 24
    assert null['active_plus_k5_cokernel_rank'] == 25
    assert null['nullspace_cokernel'] == [1029105, 1, 0, 1]
    assert Fraction(null['nullspace_cokernel'][0],
                    null['nullspace_cokernel'][1]) != 0
    assert lower['complete_degree2_and_degree3_first_s_residual_zero']
    assert k6['complete_degree6_target_residual_zero']
    assert k7['complete_degree7_target_residual_zero']
    assert k4['degree4_active_modular_ranks'] == {'65521': 32, '65537': 32}
    assert k5['independent_modular_ranks'] == {'65521': 37, '65537': 37}
    assert null['independent_modular_ranks'] == {
        '65521': [24, 25], '65537': [24, 25]}
    report = {
        'schema': 'hook429_k3_first_s_degree45_surjectivity_v1',
        'passed': True,
        'target_band_dimensions': [32, 38],
        'source_correction_column_dimensions': [57, 71],
        'degree4_active_rank': 32,
        'degree5_active_rank': 37,
        'degree4_active_null_wedge_cokernel_response': [1029105, 1],
        'triangular_first_s_join_rank': 70,
        'first_s_target_degree2_and3_previously_canceled': True,
        'first_s_target_degree4_and5_soluble_for_arbitrary_rhs': True,
        'proof': 'At first order in s, new degree-four and degree-five source coefficients act through the s=0 triangular block [A4,0; W4,A5] on target degrees four and five. The complete A4 is onto rank 32. A displayed A4-null vector in the restricted 31-column subfamily has nonzero pairing 1029105 with the unique A5 cokernel functional 21*row6+11*row7. Therefore W4 maps ker A4 onto coker A5. Since A5 has rank 37 on 38 rows, the joined triangular map is onto all 70 target rows for every right-hand side. These source corrections do not alter already canceled first-s target degrees two and three. The rank increment is independently checked at two Gaussian primes in the source receipts.',
        'boundary': 'Existence of first-order s corrections in target bands four and five for the displayed head, not explicit coefficients, not all first-order target bands, and not a complete regular polynomial identity. New corrections can affect target degree six and above. Componentwise source constraints, gauge descent and irreducibility remain open.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p)
                         for p in (*paths, Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'sha256': sha(OUT), 'joined_rank': 70}))


if __name__ == '__main__':
    main()
