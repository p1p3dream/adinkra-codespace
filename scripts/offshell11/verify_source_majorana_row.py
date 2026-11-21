#!/usr/bin/env python3
"""Check the printed Part II Majorana row formula in the chosen basis."""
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
    gamma_internal_0 = np.frombuffer(stream.read(1024), dtype=np.int8).reshape(32, 32).astype(np.int64)

identity = np.eye(32, dtype=np.int64)
assert np.array_equal(gamma_internal_0.T, -gamma_internal_0)
assert np.array_equal(gamma_internal_0 @ gamma_internal_0, -identity)
# gamma_P,0 = i*gamma_I^0; mathcal C_P = -gamma_P,0.
# Therefore mathcal C_P^T = gamma_P,0 exactly. Both are represented
# by the same integer matrix multiplying i, so all 1024 entries agree.
source_bar_imaginary_part = gamma_internal_0
source_majorana_row_imaginary_part = -gamma_internal_0.T
assert np.array_equal(source_majorana_row_imaginary_part, source_bar_imaginary_part)
assert np.array_equal(source_bar_imaginary_part @ source_bar_imaginary_part, -identity)

# For coordinate-real psi, (C psi)^T = psi^dagger gamma_0. For a
# purely imaginary basis vector, the two rows have opposite signs.
real_column = identity[:, 0]
real_majorana_row = real_column @ source_majorana_row_imaginary_part
real_dirac_bar = real_column @ source_bar_imaginary_part
assert np.array_equal(real_majorana_row, real_dirac_bar)
assert np.count_nonzero(real_majorana_row) == 1
imaginary_majorana_row = -real_column @ gamma_internal_0
imaginary_dirac_bar = real_column @ gamma_internal_0
assert not np.array_equal(imaginary_majorana_row, imaginary_dirac_bar)

print(json.dumps({
    'schema': 'offshell11-source-majorana-row-v1',
    'basis_sha256': layout['sha256'],
    'part2_source_tex_sha256': '216047199d2f21e42996ed113274f74f86ed5370a836de5a7582919e2469577a',
    'printed_formula': 'psi^c=(mathcal C psi)^T, mathcal C=-gamma_0; this is a row-spinor formula',
    'dirac_bar_formula': 'bar psi=psi^dagger gamma_0',
    'chosen_basis_identity': 'mathcal C^T=gamma_0',
    'matrix_entries_checked': 1024,
    'coordinate_real_spinor_rows_agree': True,
    'imaginary_basis_vector_rows_disagree': True,
    'conditional_equivalence': 'bar psi=psi^c iff psi is coordinate-real in the chosen basis, because gamma_0 is invertible',
    'scope': 'printed Part II row-conjugation formulas only; no assertion that the paper explicitly imposes this equality, no full field/parameter reality or source-to-payload bridge',
}, indent=2, sort_keys=True))
