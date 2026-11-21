#!/usr/bin/env python3
"""Bind all three coefficients of the polynomial transverse second lift."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
FILES = {
    'leading': BASE / 'null320_lowtype.json',
    'first_v1': BASE / 'coupled_vector_320_theta2_first_lift_witness_v1.json',
    'first_v1_independent': BASE / 'coupled_vector_320_theta2_first_lift_independent_v1.json',
    'first_w1': BASE / 'coupled_vector_320_theta2_transverse_first_lift_v1.json',
    'second_v1_squared': BASE / 'coupled_vector_320_theta2_second_full_forward_v1.json',
    'second_mixed': BASE / 'coupled_vector_320_transverse_mixed_second_full_v1.json',
    'second_w1_squared': BASE / 'coupled_vector_320_transverse_pure_second_full_v1.json',
}
OUT = BASE / 'coupled_vector_320_transverse_second_binder_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    data = {name: json.loads(path.read_text()) for name, path in FILES.items()}
    assert all(item['passed'] for item in data.values())
    assert data['leading']['kernel_L330_values'][0] == [2112, 0]
    assert data['first_v1']['leading_L330_scalar'] == [2112, 0]
    assert data['first_w1']['leading_L330_scalar'] == [2112, 0]
    assert data['first_v1']['full_real_and_imaginary_residual_zero']
    assert data['first_w1']['full_real_and_imaginary_residual_zero']
    assert data['first_v1_independent']['all_exact_integer_residuals_zero']
    assert data['second_v1_squared']['passed']
    assert data['second_mixed']['nonzero_full_residual_keys'] == 0
    assert data['second_w1_squared']['nonzero_full_residual_keys'] == 0
    report = {
        'schema': 'direct-splitting-coupled-vector-320-transverse-second-binder-v1',
        'passed': True,
        'momentum_family': 'p=t(v1+s w1), p(s)^2=s at t=1',
        'formal_source': 'a0+t(a1_v+s a1_w)+t^2(a2_vv+s a2_vw+s^2 a2_ww)',
        'leading_scalar_L330': [2112, 0],
        'equation_coefficients_zero': [
            't^0', 't^1 s^0', 't^1 s^1',
            't^2 s^0', 't^2 s^1', 't^2 s^2',
        ],
        'full_second_order_residual_receipts': {
            's^0': str(FILES['second_v1_squared'].relative_to(ROOT)),
            's^1': str(FILES['second_mixed'].relative_to(ROOT)),
            's^2': str(FILES['second_w1_squared'].relative_to(ROOT)),
        },
        'bindings': {name: {'path': str(path.relative_to(ROOT)), 'sha256': sha(path)}
                     for name, path in FILES.items()},
        'boundary': ('An O-integral polynomial source through momentum order '
                     'two for the projected coupled 320 equation. This does '
                     'not prove third-order transverse lifting, old C_sigma '
                     'membership, intrinsic Fhat scalar transfer, gauge '
                     'quotient, irreducibility, or off-shell supergravity.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'coefficients': report['equation_coefficients_zero']}))


if __name__ == '__main__':
    main()
