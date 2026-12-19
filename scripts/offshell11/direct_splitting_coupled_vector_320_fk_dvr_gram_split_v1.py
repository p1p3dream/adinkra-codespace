#!/usr/bin/env python3
"""Exact first-order near-null Gram deformation in the fixed FK rotor."""

import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_scalar_gate as scalar

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
FK = ROOT / 'results/constrained_construction_fock256_join_v1/normal.json.bin'
REGULAR = BASE / 'coupled_vector_320_regular_dvr_derivatives_v1.json'
OUT = BASE / 'coupled_vector_320_fk_dvr_gram_split_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rotated_action(label, mask, s):
    """D'_i=partial_i+2*theta'_i (active) or partial_i+2s*theta'_i."""
    bit = 1 << label
    parity = -1 if (mask & (bit - 1)).bit_count() & 1 else 1
    if mask & bit:
        return {mask ^ bit: parity}
    coefficient = 2 if label < 16 else 2 * s
    return {mask | bit: parity * coefficient} if coefficient else {}


def anticommutator(a, b, mask, s):
    out = defaultdict(int)
    for first, second in ((a, b), (b, a)):
        for middle, v in rotated_action(second, mask, s).items():
            for target, w in rotated_action(first, middle, s).items():
                out[target] += v * w
    return {key: value for key, value in out.items() if value}


def main():
    assert json.loads(REGULAR.read_text())['passed']
    raw = np.frombuffer(FK.read_bytes(), dtype='<i8', count=2048,
                        offset=176).reshape(32, 32, 2)
    rotor = raw[..., 0] + 1j * raw[..., 1]
    inverse2 = 2 * np.linalg.inv(rotor)
    assert np.array_equal(rotor @ inverse2, 2 * np.eye(32))
    gamma, charge, _ = scalar.frame()
    h0 = -charge @ gamma[1]
    h1 = -charge @ gamma[6]
    assert np.array_equal(h0, h0.T) and np.array_equal(h1, h1.T)
    b0 = rotor @ h0 @ rotor.T
    b1 = rotor @ h1 @ rotor.T
    want0 = np.diag([2] * 16 + [0] * 16)
    want1 = np.diag([0] * 16 + [2] * 16)
    assert np.array_equal(b0, want0)
    assert np.array_equal(b1, want1)
    assert np.array_equal(h0, inverse2 @ want0 @ inverse2.T / 4)
    assert np.array_equal(h1, inverse2 @ want1 @ inverse2.T / 4)
    probe_masks = (0, 1, 1 << 16, (1 << 16) - 1, 0x55555555)
    checks = 0
    for s in (0, 1, 2, -1):
        for mask in probe_masks:
            for a in range(32):
                for b in range(32):
                    wanted = {mask: 4 * (1 if a < 16 else s)} if a == b and (a < 16 or s) else {}
                    assert anticommutator(a, b, mask, s) == wanted
                    checks += 1
    # One coefficient mutation breaks the exact split.
    mutant = b1.copy()
    mutant[16, 16] += 1
    assert not np.array_equal(mutant, want1)
    report = {
        'schema': 'coupled-vector-320-fk-dvr-gram-split-v1',
        'passed': True,
        'momentum': 'p(s)=v1+s*w1, s=p^2',
        'rotated_half_gram_constant_diagonal': [2] * 16 + [0] * 16,
        'rotated_half_gram_s_linear_diagonal': [0] * 16 + [2] * 16,
        'offdiagonal_entries': 0,
        'generic_gram_determinant': '2^32*s^16',
        'first_order_deformation': 'In this constant rotor, the formerly null 16-charge block acquires anticommutator 4*s*I16; there is no cross-block Gram mixing. This fixes the new Clifford contraction term needed by a first-order regular-DVR lift calculation.',
        'regular_rotated_odd_coordinates': "theta_prime=R^(-T)*theta; D_prime=R*D, with R the saved constant FK rotor",
        'regular_rotated_derivative': "D_prime_i=left_partial(theta_prime_i)+2*theta_prime_i for i<16; D_prime_i=left_partial(theta_prime_i)+2*s*theta_prime_i for i>=16",
        'sampled_rotated_anticommutator_checks': checks,
        'inverse_rotor_reconstruction_checked': True,
        'single_entry_mutation_detected': True,
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (FK, REGULAR, Path(scalar.__file__), Path(__file__))},
        'boundary': 'Exact near-null charge-Gram split, not the full deformed coupled 320 operator. It does not show whether the finite null scalar section lifts to first order or has nonzero physical readout.'
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT)}))


if __name__ == '__main__':
    main()
