#!/usr/bin/env python3
"""Triangular first-s solvability from target degree four through seven."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
LOWER = BASE / 'hook429_k3_k4_first_s_two_band_repair_v2.json'
BASE45 = BASE / 'hook429_k3_first_s_degree45_surjectivity_v1.json'
K5 = BASE / 'hook429_k3_k5_second_symbol_lift_v1.json'
K6 = BASE / 'hook429_k3_k6_full_symbol_lift_v1.json'
K7 = BASE / 'hook429_k3_k7_full_symbol_lift_v1.json'
REPAIR6 = BASE / 'hook429_k3_k6_targeted_symbol_repair_v1.json'
REPAIR7 = BASE / 'hook429_k3_k7_targeted_symbol_repair_v1.json'
OUT = BASE / 'hook429_k3_first_s_degree47_surjectivity_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    paths = (LOWER, BASE45, K5, K6, K7, REPAIR6, REPAIR7)
    lower, base, k5, k6, k7, repair6, repair7 = [
        json.loads(p.read_text()) for p in paths]
    assert all(x['passed'] for x in (lower, base, k5, k6, k7, repair6, repair7))
    assert lower['complete_degree2_and_degree3_first_s_residual_zero']
    assert base['triangular_first_s_join_rank'] == 70
    assert base['first_s_target_degree4_and5_soluble_for_arbitrary_rhs']
    assert k5['degree5_active_matrix_shape'] == [38, 71]
    assert k5['degree5_active_exact_rank'] == 37
    assert repair6['degree5_active_nullity'] == 34
    assert repair6['nullspace_wedge_response_rank'] == 2
    assert repair6['active_plus_wedge_rank'] == 39
    assert k6['degree6_active_shape'] == [46, 85]
    assert k6['degree6_active_rank'] == 44
    assert repair7['degree6_active_nullity'] == 41
    assert repair7['nullspace_wedge_response_rank'] == 2
    assert repair7['active_plus_wedge_rank'] == 46
    assert k7['degree7_active_shape'] == [54, 97]
    assert k7['degree7_active_rank'] == 52
    assert repair6['independent_modular_ranks'] == {
        '65521': {'active': 37, 'active_plus_wedge': 39},
        '65537': {'active': 37, 'active_plus_wedge': 39}}
    assert repair7['independent_modular_ranks'] == {
        '65521': {'active': 44, 'active_plus_wedge': 46},
        '65537': {'active': 44, 'active_plus_wedge': 46}}
    assert sum((32, 38, 46, 54)) == 170
    report = {
        'schema': 'hook429_k3_first_s_degree47_surjectivity_v1',
        'passed': True,
        'source_correction_column_dimensions': [57, 71, 85, 97],
        'target_band_dimensions': [32, 38, 46, 54],
        'active_ranks': [32, 37, 44, 52],
        'successive_active_null_wedge_cokernel_response_ranks': [1, 2, 2],
        'triangular_first_s_join_rank': 170,
        'first_s_target_degree2_and3_previously_canceled': True,
        'first_s_target_degree4_through7_soluble_for_arbitrary_rhs': True,
        'proof': 'The s=0 correction operator from source degrees four through seven to target degrees four through seven is block lower-bidiagonal, with active diagonal blocks A4..A7 and radical-wedge subdiagonal blocks W4..W6. A4 is onto 32 rows. Each later active cokernel has dimensions 1, 2 and 2, and the preceding wedge maps the kernel of A4, A5 and A6 onto those cokernels with ranks 1, 2 and 2. Sequential exact lifting therefore solves arbitrary target right-hand sides in dimensions 32, 38, 46 and 54, giving total rank 170. The input ranks and response ranks are exact Gaussian-rational with two-prime controls. These new corrections cannot affect already canceled first-s target degrees two and three.',
        'boundary': 'Existence of first-order s corrections for target degrees four through seven for the displayed head, not explicit coefficients, not target degree eight or any second-order s band, and not a complete regular polynomial identity. Componentwise source constraints, gauge descent and irreducibility remain open.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p)
                         for p in (*paths, Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'sha256': sha(OUT), 'joined_rank': 170}))


if __name__ == '__main__':
    main()
