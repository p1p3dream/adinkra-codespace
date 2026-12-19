#!/usr/bin/env python3
"""Bind the complete exact s^3 third-order correction chain."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
NAMES = [
    'coupled_vector_320_transverse_third_s3_defect_v1.json',
    'coupled_vector_320_transverse_third_s3_integer_bound_v1.json',
    'coupled_vector_320_transverse_theta8_k5_transport_swap_v1.json',
    'coupled_vector_320_transverse_theta8_highgrade_transport_swap_v1.json',
    'coupled_vector_320_transverse_third_s3_old_rank_v1.json',
    'coupled_vector_320_transverse_third_s3_old_exact_v1.json',
    'coupled_vector_320_transverse_third_s3_full_residual_v2.json',
    'coupled_vector_320_transverse_theta8_k8_transport_swap_v1.json',
    'coupled_vector_320_transverse_third_s3_spill_joint_rank_v1.json',
    'coupled_vector_320_transverse_third_s3_spill_exact_v1.json',
    'coupled_vector_320_transverse_third_s3_delta_full_forward_v1.json',
]
OUT = BASE/'coupled_vector_320_transverse_third_s3_binder_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    items = {name: json.loads((BASE/name).read_text()) for name in NAMES}
    assert all(item['passed'] for item in items.values())
    initial = items['coupled_vector_320_transverse_third_s3_full_residual_v2.json']
    final = items['coupled_vector_320_transverse_third_s3_delta_full_forward_v1.json']
    assert initial['nonzero_full_residual_keys'] == 28560
    assert initial['nonzero_by_radical_grade'] == {'7': 28560}
    assert final['initial_spill_keys'] == 28560
    assert final['nonzero_full_residual_keys'] == 0
    assert final['conservative_total_per_key_bound'] < 2**53
    assert items['coupled_vector_320_transverse_third_s3_integer_bound_v1.json'][
        'per_target_intermediate_L1_bound'] < 2**53
    report = {
        'schema': 'direct-splitting-coupled-vector-320-transverse-third-s3-binder-v1',
        'passed': True,
        'momentum_family': 'p=t(v1+s w1)',
        'coefficient': 't^3 s^3',
        'original_selected_defect_keys': 12365,
        'initial_full_grade7_spill_keys': 28560,
        'final_full_nonzero_residual_keys': 0,
        'final_full_target_keys_visited': final['visited_target_keys'],
        'final_replay_forward_records': final['forward_records'],
        'final_replay_integer_bound': final['conservative_total_per_key_bound'],
        'bindings': {str((BASE/name).relative_to(ROOT)): sha(BASE/name)
                     for name in NAMES} | {str(Path(__file__).relative_to(ROOT)):
                                           sha(Path(__file__))},
        'boundary': ('Certifies only the s-cubed third-order coefficient of '
                     'the projected coupled-parent equation for the displayed '
                     'lower-order representative. The s-linear and s-squared '
                     'third coefficients, higher orders, old source '
                     'constraints, intrinsic physical image, gauge quotient '
                     'and irreducibility remain open.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'final_nonzero': 0, 'visited': final['visited_target_keys']}))


if __name__ == '__main__':
    main()
