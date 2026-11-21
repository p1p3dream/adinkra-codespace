#!/usr/bin/env python3
"""Full Rarita-Schwinger kinetic operator join in the chosen Part II gamma basis."""
import hashlib
import json
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
formats = json.loads((ROOT / 'docs/11d-offshell-work/P00/legacy-layouts.json').read_text())['formats']
for key in ('H1760MJ1', 'EQSUSYP1'):
    layout = formats[key]
    path = ROOT / layout['path']
    assert path.stat().st_size == layout['expected_bytes']
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            digest.update(block)
    assert digest.hexdigest() == layout['sha256']

basis = ROOT / formats['H1760MJ1']['path']
with basis.open('rb') as stream:
    stream.seek(8 + 2 * 1024 * 8)
    gamma_i = np.frombuffer(stream.read(11 * 1024), dtype=np.int8).reshape(11, 32, 32).astype(np.int64)
    charge_i = np.frombuffer(stream.read(1024), dtype=np.int8).reshape(32, 32).astype(np.int64)
assert np.array_equal(charge_i, -gamma_i[0])

layout = formats['EQSUSYP1']
kf = np.memmap(ROOT / layout['path'], dtype='<i2', mode='r', offset=layout['arrays'][1]['offset'], shape=(11, 352, 352))
checked = 0
nonzero = 0
mutation_hits = 0
for momentum in range(11):
    for left in range(11):
        for right in range(11):
            if len({left, momentum, right}) != 3:
                expected = np.zeros((32, 32), dtype=np.int64)
            else:
                # Part II Eq.(3frs1): -i/2 bar(psi)_a gamma_P^{a p b} partial_p psi_b.
                # In the permitted representation gamma_P=i gamma_I and
                # bar matrix gamma_P,0=i gamma_I,0. Dividing the resulting
                # coefficient by i/2 leaves C_I gamma_I^a gamma_I^p gamma_I^b.
                expected = charge_i @ gamma_i[left] @ gamma_i[momentum] @ gamma_i[right]
            actual = kf[momentum, left * 32:(left + 1) * 32, right * 32:(right + 1) * 32]
            assert np.array_equal(actual, expected), (momentum, left, right)
            checked += actual.size
            nonzero += int(np.count_nonzero(actual))
            if left == 1 and momentum == 0 and right == 2:
                mutation_hits = int(np.count_nonzero(actual + expected))
                assert mutation_hits == 32
assert checked == 11 * 352 * 352
assert np.array_equal(kf, kf.transpose(0, 2, 1))
print(json.dumps({
    'schema': 'offshell11-source-gravitino-kinetic-v1',
    'source': 'arXiv:0901.3954 Part II Eq.(3frs1) and gamma/bar Eqs.(3frs2)-(3frs7)',
    'chosen_source_gamma': 'i Gamma_I',
    'source_dirac_bar_matrix': '-i C_I',
    'formal_derivative_phase': 'none',
    'identity': 'source free Rarita-Schwinger coefficient divided by i/2 = stored KF',
    'coefficients_checked': checked,
    'nonzero_coefficients': nonzero,
    'wrong_global_sign_mutation_hits_in_forced_block': mutation_hits,
    'H1760MJ1_sha256': formats['H1760MJ1']['sha256'],
    'EQSUSYP1_sha256': layout['sha256'],
    'scope': 'free fermionic action operator in chosen complex basis; Grassmann reality, Fourier and action normalization remain open',
}, indent=2, sort_keys=True))
