#!/usr/bin/env python3
"""Exact 320 first-D target symbol distinct from the tied spinor trace."""
import hashlib
import itertools
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_scalar_gate as scalar
import vector_scalar_grade_inventory as b5
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

OUT = ROOT / 'results/direct_splitting_fourform330_d1_20261031/symbol320.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    g, c, h = scalar.frame()
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    zero = np.zeros((32, 32), dtype=complex)
    eye = np.eye(32, dtype=np.int64)
    if not np.array_equal(c @ c, -eye):
        raise AssertionError('charge inverse')
    for i in range(11):
        for j in range(11):
            target = 2 * metric[i] * eye if i == j else zero
            if not np.array_equal(gamma[i] @ gamma[j] + gamma[j] @ gamma[i], target):
                raise AssertionError('orthonormal Clifford frame')
    dual_gamma = [c @ x @ (-c) for x in gamma]
    checked = 0
    witness = None
    for ext in itertools.combinations(range(11), 4):
        four = c.copy()
        for a in ext:
            four = four @ gamma[a]
        u = [zero.copy() for _ in range(11)]
        for position, a in enumerate(ext):
            triple = c.copy()
            for b in ext[:position] + ext[position + 1:]:
                triple = triple @ gamma[b]
            u[a] = metric[a] * (-1 if position & 1 else 1) * triple
        trace = sum((metric[a] * dual_gamma[a] @ u[a] for a in range(11)), zero.copy())
        if not np.array_equal(trace, 4 * four):
            raise AssertionError(f'gamma trace factor {ext}')
        projected = [11 * x - dual_gamma[a] @ trace for a, x in enumerate(u)]
        check = sum((metric[a] * dual_gamma[a] @ projected[a]
                     for a in range(11)), zero.copy())
        if np.any(check):
            raise AssertionError(f'320 gamma trace {ext}')
        checked += 11 * 1024
        if ext == (2, 3, 4, 5):
            for a, matrix in enumerate(projected):
                for row in range(32):
                    for col in range(32):
                        if matrix[row, col]:
                            witness = [list(ext), a, row, col,
                                       int(matrix[row, col].real), int(matrix[row, col].imag)]
                            break
                    if witness:
                        break
                if witness:
                    break
    if checked != 330 * 11 * 1024 or witness is None:
        raise AssertionError('complete 320 coefficient check')
    # Mutating the free-vector metric conversion on an explicitly timelike
    # four-form must break the all-330 trace identity.
    ext = (1, 2, 3, 4)
    four = c.copy()
    for a in ext:
        four = four @ gamma[a]
    time_trace = zero.copy()
    wrong_time_trace = zero.copy()
    for position, a in enumerate(ext):
        term = c.copy()
        for b in ext[:position] + ext[position + 1:]:
            term = term @ gamma[b]
        term *= metric[a] * (-1 if position & 1 else 1)
        time_trace += metric[a] * dual_gamma[a] @ term
        wrong_time_trace += metric[a] * dual_gamma[a] @ (-term if a == 1 else term)
    if not np.array_equal(time_trace, 4 * four) or np.array_equal(wrong_time_trace, 4 * four):
        raise AssertionError('timelike metric mutation undetected')
    report = {
        'schema': 'direct-splitting-fourform330-d1-320-symbol-v1',
        'passed': True,
        'target': 'gamma-traceless vector-spinor W320=[10001]',
        'definition': '4 U_a(A)=eta_a sign(a,abcd) C Gamma_(remaining three) D A_abcd; T=Gamma^a U_a; 11 P320(U)_a=11 U_a-Gamma_a T',
        'hom_multiplicity': 1, 'target_dimension': b5.b5_dimension('10001'),
        'all_330_fourform_gamma_trace_checks': checked,
        'nonzero_320_coefficient_witness': witness,
        'timelike_metric_mutation_detected': True,
        'structural_boundary': 'The W320 projection is distinct from the spinor32 trace: setting P320(U)=0 does not algebraically set T=0. This is only an operator-symbol contract. No K36/K84 source kernel, C_sigma membership, scalar Fhat image or head is computed.',
        'bindings': {str(path.relative_to(ROOT)): sha(path)
                     for path in (cd.GAMMA, cd.SCREEN)},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'checked': checked, 'witness': witness}))


if __name__ == '__main__':
    main()
