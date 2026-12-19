#!/usr/bin/env python3
"""Check both allowed overall Clifford phases against the printed Part II laws."""
import hashlib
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
    frozen_gamma = np.frombuffer(stream.read(11 * 1024), dtype=np.int8).reshape(11, 32, 32).astype(np.int64)
    frozen_charge = np.frombuffer(stream.read(1024), dtype=np.int8).reshape(32, 32).astype(np.int64)

identity = np.eye(32, dtype=np.int64)
assert np.array_equal(frozen_charge, -frozen_gamma[0])
assert not np.array_equal(frozen_gamma[0].conj(), -frozen_gamma[0])
branches = []
for sign in (1, -1):
    raised = (sign * 1j) * frozen_gamma
    lowered = raised.copy()
    lowered[1:] *= -1
    assert all(np.array_equal(gamma.conj(), -gamma) for gamma in lowered)
    assert np.array_equal(lowered[0].conj().T, lowered[0])
    assert all(np.array_equal(lowered[a].conj().T, -lowered[a]) for a in range(1, 11))
    for a in range(11):
        assert np.array_equal(lowered[a].T, -lowered[0] @ lowered[a] @ lowered[0])
        for b in range(11):
            coefficient = 2 if a == b == 0 else -2 if a == b else 0
            assert np.array_equal(lowered[a] @ lowered[b] + lowered[b] @ lowered[a],
                                  coefficient * identity)
    mutated = lowered.copy()
    mutated[1, 0, 0] += 1
    assert not np.array_equal(mutated[1] @ mutated[1] * 2, -2 * identity)
    dirac_bar = lowered[0]
    charge = -lowered[0]
    assert np.array_equal(dirac_bar, (-sign * 1j) * frozen_charge)
    assert np.array_equal(charge.T, dirac_bar)
    volume = identity.astype(complex)
    for gamma in raised:
        volume = volume @ gamma
    assert np.array_equal(volume, (sign * 1j) * identity)
    branches.append({
        'raised_gamma_relative_frozen': '+i' if sign == 1 else '-i',
        'dirac_bar_relative_frozen_charge': '-i' if sign == 1 else '+i',
        'charge_conjugation_relative_frozen_charge': '+i' if sign == 1 else '-i',
        'raised_clifford_volume': '+i I' if sign == 1 else '-i I',
        'ordered_clifford_pairs': 121,
        'transpose_identities': 11,
        'hermiticity_identities': 11,
        'majorana_row_matrix_entries': 1024,
    })

print(json.dumps({
    'schema': 'offshell11-clifford-phase-branches-v1',
    'basis_sha256': layout['sha256'],
    'part2_source_tex_sha256': '216047199d2f21e42996ed113274f74f86ed5370a836de5a7582919e2469577a',
    'source': 'arXiv:0901.3954 Part II section 2 Eqs.(3frs2)-(3frs7)',
    'branches': branches,
    'unphased_real_gamma_rejected': True,
    'spatial_entry_mutation_detected': True,
    'scope': 'two chosen complex matrix realizations; no scalar-field, Fourier or real source equivalence',
}, indent=2, sort_keys=True))
