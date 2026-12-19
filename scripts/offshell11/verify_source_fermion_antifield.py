#!/usr/bin/env python3
"""Full Part II free gravitino antifield operator versus frozen KF."""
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

with (ROOT / formats['H1760MJ1']['path']).open('rb') as stream:
    stream.seek(8 + 2 * 1024 * 8)
    gamma_i = np.frombuffer(stream.read(11 * 1024), dtype=np.int8).reshape(11, 32, 32).astype(np.int64)
    charge_i = np.frombuffer(stream.read(1024), dtype=np.int8).reshape(32, 32).astype(np.int64)
assert np.array_equal(charge_i, -gamma_i[0])

layout = formats['EQSUSYP1']
kf = np.memmap(ROOT / layout['path'], dtype='<i2', mode='r', offset=layout['arrays'][1]['offset'], shape=(11, 352, 352))
checked = 0
nonzero = 0
spinor_antisymmetry_checks = 0
mutation_hits = 0
for momentum in range(11):
    for output_vector in range(11):
        for input_vector in range(11):
            if len({momentum, output_vector, input_vector}) != 3:
                columnized = np.zeros((32, 32), dtype=np.int64)
            else:
                # Part II Eq.(3frs14a): delta psi*^mu = -i partial_rho
                # bar(psi)_lambda gamma_P^{rho lambda mu}. With gamma_P=i gamma_I,
                # bar matrix i gamma_I^0=-i C_I. Transposing the printed row
                # spinor to output-column convention and factoring -i leaves
                # -(C_I gamma_I^{rho lambda mu})^T.
                ordered = charge_i @ gamma_i[momentum] @ gamma_i[input_vector] @ gamma_i[output_vector]
                assert np.array_equal(ordered.T, -ordered)
                spinor_antisymmetry_checks += 1
                columnized = -ordered.T
            actual = kf[momentum, output_vector * 32:(output_vector + 1) * 32,
                        input_vector * 32:(input_vector + 1) * 32]
            assert np.array_equal(columnized, actual), (momentum, output_vector, input_vector)
            checked += actual.size
            nonzero += int(np.count_nonzero(actual))
            if (momentum, output_vector, input_vector) == (0, 1, 2):
                mutation_hits = int(np.count_nonzero(actual + columnized))
                assert mutation_hits == 32
assert checked == 11 * 352 * 352
assert spinor_antisymmetry_checks == 11 * 10 * 9
print(json.dumps({
    'schema': 'offshell11-source-fermion-antifield-v1',
    'source': 'arXiv:0901.3954 Part II Eq.(3frs14a), free Rarita-Schwinger antifield equation',
    'chosen_source_gamma': 'i Gamma_I',
    'printed_row_to_stored_column': 'transpose and factor -i',
    'identity': 'columnized source delta psi* coefficient divided by -i = stored KF',
    'coefficients_checked': checked,
    'nonzero_coefficients': nonzero,
    'C_gamma3_antisymmetry_blocks': spinor_antisymmetry_checks,
    'wrong_sign_mutation_hits_in_forced_block': mutation_hits,
    'H1760MJ1_sha256': formats['H1760MJ1']['sha256'],
    'EQSUSYP1_sha256': layout['sha256'],
    'scope': 'formal free antifield operator before Fourier, real Majorana and Grassmann left/right derivative conventions',
}, indent=2, sort_keys=True))
