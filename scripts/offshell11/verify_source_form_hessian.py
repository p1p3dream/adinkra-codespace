#!/usr/bin/env python3
"""Full formal three-form Hessian from the printed free action versus KB."""
import hashlib
import itertools
import json
import random
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
layout = json.loads((ROOT / 'docs/11d-offshell-work/P00/legacy-layouts.json').read_text())['formats']['EQSUSYP1']
path = ROOT / layout['path']
assert path.stat().st_size == layout['expected_bytes']
digest = hashlib.sha256()
with path.open('rb') as stream:
    for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
        digest.update(block)
assert digest.hexdigest() == layout['sha256']

sym = list(itertools.combinations_with_replacement(range(11), 2))
tri = list(itertools.combinations(range(11), 3))
quad = list(itertools.combinations(range(11), 4))
assert (len(sym), len(tri), len(quad)) == (66, 165, 330)
sym_index = {pair: index for index, pair in enumerate(sym)}
tri_index = {triple: index for index, triple in enumerate(tri)}

# Part I Eq.(fract): L_A=-F_{abcd}F^{abcd}/(2*4!). With unweighted
# F_{abcd}=partial_[a A_bcd], each sorted quadruple appears 4! times,
# so its independent-coordinate Hessian is minus the metric-weighted
# outer product of the four incidence rows.
hessian = np.zeros((66, 165, 165), dtype=np.int16)
for indices in quad:
    source_metric_product = -1 if 0 in indices else 1
    for first in range(4):
        row = tri_index[indices[:first] + indices[first + 1:]]
        for second in range(4):
            col = tri_index[indices[:second] + indices[second + 1:]]
            momentum = sym_index[tuple(sorted((indices[first], indices[second])))]
            hessian[momentum, row, col] -= source_metric_product * (-1) ** (first + second)

kb = np.memmap(path, dtype='<i2', mode='r', offset=layout['arrays'][0]['offset'], shape=(66, 232, 232))
stored_form = kb[:, 66:231, 66:231]
assert np.array_equal(hessian, -stored_form)
assert np.array_equal(hessian, hessian.transpose(0, 2, 1))
assert np.count_nonzero(hessian) > 0
probe = (sym_index[(0, 0)], tri_index[(1, 2, 3)], tri_index[(1, 2, 3)])
assert int(hessian[probe]) == 1 and int(stored_form[probe]) == -1
assert int(hessian[probe]) != int(stored_form[probe])
direct_action_evaluations = 0
for seed in range(16):
    rng = random.Random(110500 + seed)
    p = [rng.randrange(-2, 3) for _ in range(11)]
    fields = [rng.randrange(-2, 3) for _ in range(165)]
    twice_lagrangian = 0
    for indices in quad:
        strength = sum((-1) ** position * p[axis]
                       * fields[tri_index[indices[:position] + indices[position + 1:]]]
                       for position, axis in enumerate(indices))
        twice_lagrangian -= (-1 if 0 in indices else 1) * strength * strength
    contracted = sum(int(hessian[slot, row, col]) * p[u] * p[v]
                     * fields[row] * fields[col]
                     for slot, (u, v) in enumerate(sym)
                     for row in range(165) for col in range(165)
                     if hessian[slot, row, col])
    assert twice_lagrangian == contracted, seed
    direct_action_evaluations += 1
print(json.dumps({
    'schema': 'offshell11-source-form-hessian-v1',
    'source': 'arXiv:0901.3651 Part I Eq.(fract), free three-form action and unweighted brackets',
    'source_signature': '(+,-,...,-)',
    'stored_signature': '(-,+,...,+)',
    'formal_derivative_phase': 'none',
    'identity': 'source independent-coordinate three-form Hessian = -stored KB three-form block',
    'coefficients_checked': int(hessian.size),
    'nonzero_coefficients': int(np.count_nonzero(hessian)),
    'max_abs_coefficient': int(np.max(np.abs(hessian))),
    'metric_p0_diagonal_sign_mutation_detected': True,
    'direct_action_evaluations': direct_action_evaluations,
    'EQSUSYP1_sha256': layout['sha256'],
    'scope': 'free three-form action sector only; metric, gravitino, Fourier and field rescalings remain open',
}, indent=2, sort_keys=True))
