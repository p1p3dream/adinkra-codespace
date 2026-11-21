#!/usr/bin/env python3
"""Exact check of Part II's printed gamma, transpose and conjugation laws."""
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
zero = np.zeros((32, 32), dtype=np.int64)
assert np.array_equal(frozen_charge, -frozen_gamma[0])
assert np.array_equal(frozen_gamma[0].T, -frozen_gamma[0])
assert all(np.array_equal(frozen_gamma[a].T, frozen_gamma[a]) for a in range(1, 11))

# Source gamma with raised index: i times the frozen real gamma.
# Source lower gamma uses sigma=(+,-,...,-).
raised = 1j * frozen_gamma
lowered = raised.copy()
lowered[1:] *= -1
assert all(np.array_equal(x.conj(), -x) for x in lowered)
assert np.array_equal(lowered[0].conj().T, lowered[0])
assert all(np.array_equal(lowered[a].conj().T, -lowered[a]) for a in range(1, 11))
for a in range(11):
    assert np.array_equal(lowered[a].T, -lowered[0] @ lowered[a] @ lowered[0])
    for b in range(11):
        expected = (2 if a == b == 0 else -2 if a == b else 0) * identity
        assert np.array_equal(lowered[a] @ lowered[b] + lowered[b] @ lowered[a], expected)

source_dirac_bar_matrix = lowered[0]
source_charge_conjugation_matrix = -lowered[0]
assert np.array_equal(source_dirac_bar_matrix, -1j * frozen_charge)
assert np.array_equal(source_charge_conjugation_matrix, 1j * frozen_charge)
print(json.dumps({
    'schema': 'offshell11-part2-conventions-v1',
    'basis_sha256': layout['sha256'],
    'part2_source_tex_sha256': '216047199d2f21e42996ed113274f74f86ed5370a836de5a7582919e2469577a',
    'source': 'arXiv:0901.3954 Part II section 2 Eqs.(3frs2)-(3frs7)',
    'source_signature': '(+,-,...,-)',
    'chosen_raised_gamma': 'i Gamma_I^a',
    'chosen_lowered_gamma': 'sigma_ab i Gamma_I^b',
    'ordered_clifford_pairs': 121,
    'transpose_identities': 11,
    'hermiticity_identities': 11,
    'frozen_charge': '-Gamma_I^0',
    'source_dirac_bar_matrix_relative_frozen_charge': '-i',
    'source_charge_conjugation_matrix_relative_frozen_charge': '+i',
    'source_dirac_bar_is_charge_conjugation_matrix': False,
    'chosen_representation_satisfies_printed_conventions': True,
    'scope': 'chosen complex Clifford realization; no real field/parameter or Fourier bridge',
}, indent=2, sort_keys=True))
