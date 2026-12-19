#!/usr/bin/env python3
"""Check conditional star parities of the five terms in Part IV Eq.(233)."""
import hashlib
import itertools
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
work = ROOT / 'docs/11d-offshell-work/P00'
prior = json.loads((work / 'grassmann-reality-parity-v2.json').read_text())
assert prior['schema'] == 'offshell11-grassmann-reality-parity-v2'
assert prior['odd_bilinear_star_sign_by_degree'] == {'1': -1, '2': 1, '3': -1, '5': -1}
layout = json.loads((work / 'legacy-layouts.json').read_text())['formats']['H1760MJ1']
path = ROOT / layout['path']
assert path.stat().st_size == layout['expected_bytes']
assert hashlib.sha256(path.read_bytes()).hexdigest() == layout['sha256']
with path.open('rb') as stream:
    stream.seek(8 + 2 * 1024 * 8)
    gamma = np.frombuffer(stream.read(11 * 1024), dtype=np.int8).reshape(11, 32, 32).astype(np.int64)
    charge = np.frombuffer(stream.read(1024), dtype=np.int8).reshape(32, 32).astype(np.int64)
assert np.array_equal(charge, -gamma[0])

count = 0
for indices in itertools.combinations(range(11), 6):
    word = np.eye(32, dtype=np.int64)
    for a in indices:
        word = word @ gamma[a]
    # The source Dirac bar contributes -i and each raised gamma contributes i.
    matrix = (-1j) * (1j ** 6) * (charge @ word)
    assert np.count_nonzero(matrix) == 32
    assert np.array_equal(matrix.conj(), -matrix)
    assert np.array_equal(-matrix.conj(), matrix)
    count += 1
assert count == 462

star = {'i': -1, 'ktilde': -1, 'e': 1, 'omega': 1, 'A3': -1,
        'Fbar': -1, 'psi': 1, 'B1': -1, 'B2': 1,
        'B3_Dpsi': -1, 'B5': -1, 'B6': 1}
assert star['i'] * star['B1'] == star['i'] * star['B5'] == 1
star['Omega'] = star['Omega_hat'] = 1
star['Dpsi'] = star['psi']  # Source Gamma^2 and both connections are real.
assert star['ktilde'] * star['B2'] == star['Fbar']
star['Fhat'] = star['Fbar']
terms = {
    'einstein_hilbert': star['e'] * star['omega'],
    'rarita_schwinger': star['i'] * star['B3_Dpsi'],
    'form_kinetic': star['e'] * star['Fbar'] * star['Fbar'],
    'pauli_yukawa': star['ktilde'] * star['e'] * star['Fhat'] * star['B6'],
    'chern_simons': star['ktilde'] * star['A3'] * star['Fbar'] * star['Fbar'],
}
assert all(value == 1 for value in terms.values())
assert 1 * star['B2'] != star['Fbar']  # Real ktilde breaks Fhat parity.
assert 1 * star['A3'] * star['Fbar'] * star['Fbar'] != 1

print(json.dumps({
    'schema': 'offshell11-interacting-action-star-parity-v1',
    'source': 'arXiv:0901.4860 Part IV Eqs.(220),(221),(233)-(235)',
    'basis_sha256': layout['sha256'],
    'rank_six_bilinear_word_checks': count,
    'star_signs': star,
    'eq233_term_star_signs': terms,
    'real_ktilde_mutation_detected': True,
    'scope': 'conditional ordinary-Grassmann parity of displayed nonlinear action term classes; not source-imposed reality, exact interacting transformation invariance, normalization or off-shell closure',
}, indent=2, sort_keys=True))
