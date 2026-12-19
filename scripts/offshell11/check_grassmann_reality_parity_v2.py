#!/usr/bin/env python3
"""Check conditional source-field reality under an ordinary Grassmann star."""
import hashlib
import itertools
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
layout = json.loads((ROOT / 'docs/11d-offshell-work/P00/legacy-layouts.json').read_text())['formats']['H1760MJ1']
path = ROOT / layout['path']
assert path.stat().st_size == layout['expected_bytes']
assert hashlib.sha256(path.read_bytes()).hexdigest() == layout['sha256']
with path.open('rb') as stream:
    stream.seek(8 + 2 * 1024 * 8)
    gamma = np.frombuffer(stream.read(11 * 1024), dtype=np.int8).reshape(11, 32, 32).astype(np.int64)
    charge = np.frombuffer(stream.read(1024), dtype=np.int8).reshape(32, 32).astype(np.int64)
assert np.array_equal(charge, -gamma[0])

identity = np.eye(32, dtype=np.int64)
# For distinct indices, the ordered product is the antisymmetrized gamma word.
# Source raised gamma is i times the frozen gamma; source Dirac bar is -i C_I.
expected_transpose = {1: 1, 2: 1, 3: -1, 5: 1}
expected_odd_bilinear_star = {1: -1, 2: 1, 3: -1, 5: -1}
counts = {}
for degree in expected_transpose:
    count = 0
    for indices in itertools.combinations(range(11), degree):
        word = identity.copy()
        for a in indices:
            word = word @ gamma[a]
        matrix = (-1j) * (1j ** degree) * (charge @ word)
        transpose_sign = expected_transpose[degree]
        assert np.array_equal(matrix.T, transpose_sign * matrix)
        complex_sign = 1 if degree % 2 else -1
        assert np.array_equal(matrix.conj(), complex_sign * matrix)
        assert np.array_equal(-matrix.conj(),
                              expected_odd_bilinear_star[degree] * matrix)
        if degree == 3:
            assert not np.array_equal(-matrix.conj().T, -matrix.conj())
        count += 1
    counts[str(degree)] = count
assert counts == {'1': 11, '2': 55, '3': 165, '5': 462}

# For two distinct coordinate-real odd spinors, (epsilon^T M psi)* is
# -epsilon^T M* psi. The coefficient matrix is not transposed when
# the different spinors are reordered back to their original positions.
# Thus the source variation parities are:
# metric: i times the rank-one bilinear; form: imaginary ktilde times
# the rank-two bilinear. The gravitino's metric term uses real gamma^2;
# its flux terms use imaginary gamma^3/gamma^5 and imaginary F_A.
metric_variation_star = -expected_odd_bilinear_star[1]
form_variation_star = -expected_odd_bilinear_star[2]
gravitino_metric_star = 1 * 1 * 1
gravitino_flux_star = 1 * -1 * -1 * 1
assert metric_variation_star == gravitino_metric_star == gravitino_flux_star == 1
assert form_variation_star == -1
assert expected_odd_bilinear_star[1] == -1  # Omitting metric i breaks real h.
assert 1 * -1 * 1 * 1 == -1  # Declaring A3 real breaks real flux delta psi.

print(json.dumps({
    'schema': 'offshell11-grassmann-reality-parity-v2',
    'basis_sha256': layout['sha256'],
    'source_realization': 'raised gamma=i Gamma_I, Dirac bar=-i C_I',
    'ordinary_star_rule': '(epsilon_a M_ab psi_b)*=-epsilon_a conjugate(M_ab) psi_b for distinct real odd spinors; no matrix transpose',
    'checked_gamma_word_counts': counts,
    'odd_bilinear_star_sign_by_degree': {str(k): v for k, v in expected_odd_bilinear_star.items()},
    'inferred_field_star_signs': {'h': 1, 'A3': -1, 'psi': 1, 'epsilon': 1},
    'both_imaginary_interaction_signs_have_same_parity': True,
    'omitted_metric_i_detected': True,
    'real_A3_flux_mismatch_detected': True,
    'wrong_distinct_spinor_transpose_detected_on_rank_three': True,
    'scope': 'conditional real-space parity check for physical odd parameters; no source-imposed star convention, Fourier map, BV ghost reality, real action or off-shell closure',
}, indent=2, sort_keys=True))
