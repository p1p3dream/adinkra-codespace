#!/usr/bin/env python3
"""Certify that the frozen even Clifford words span all real 32-by-32 matrices."""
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

identity = np.eye(32, dtype=np.int64)
for a, b in itertools.product(range(11), repeat=2):
    expected = (-2 if a == b == 0 else 2 if a == b else 0) * identity
    assert np.array_equal(gamma[a] @ gamma[b] + gamma[b] @ gamma[a], expected)
mutated = gamma[1].copy()
mutated[0, 0] += 1
assert not np.array_equal(mutated @ mutated * 2, 2 * identity)

rows = np.arange(32)
permutation = []
sign = []
for matrix in gamma:
    assert np.all(np.count_nonzero(matrix, axis=1) == 1)
    assert np.all(np.count_nonzero(matrix, axis=0) == 1)
    position = np.argmax(np.abs(matrix), axis=1)
    values = matrix[rows, position]
    assert set(values.tolist()) <= {-1, 1}
    permutation.append(position)
    sign.append(values)

word_permutation = [None] * (1 << 11)
word_sign = [None] * (1 << 11)
word_permutation[0] = rows.copy()
word_sign[0] = np.ones(32, dtype=np.int64)
for mask in range(1, 1 << 11):
    highest = mask.bit_length() - 1
    prefix = mask ^ (1 << highest)
    left_p, left_s = word_permutation[prefix], word_sign[prefix]
    word_permutation[mask] = permutation[highest][left_p]
    word_sign[mask] = left_s * sign[highest][left_p]

even_masks = [mask for mask in range(1 << 11) if mask.bit_count() % 2 == 0]
assert len(even_masks) == 1024
labels = set()
for mask in even_masks:
    position, values = word_permutation[mask], word_sign[mask]
    trace = int(np.sum(values[position == rows]))
    assert trace == (32 if mask == 0 else 0)
    # Normalize the harmless overall sign. A duplicate would contradict
    # pairwise orthogonality of the even words.
    label = (tuple(position.tolist()), tuple((values * values[0]).tolist()))
    assert label not in labels
    labels.add(label)
assert len(labels) == 1024

print(json.dumps({
    'schema': 'offshell11-even-spinor-span-v1',
    'basis_sha256': layout['sha256'],
    'ordered_clifford_pairs': 121,
    'spatial_entry_mutation_detected': True,
    'even_words': 1024,
    'distinct_even_words_up_to_sign': len(labels),
    'nonidentity_even_word_zero_trace_checks': 1023,
    'orthogonal_basis_argument': 'For distinct even words, transpose-product is plus or minus a nonempty even word; its trace is zero. Each word has squared Frobenius norm 32.',
    'real_even_algebra': 'Mat(32,R)',
    'real_spin_commutant': 'R times identity',
    'scope': 'fixed real 32-state Spin basis and constant real-linear spinor intertwiners only; no vector-spinor, derivative-mixing or physical reality bridge',
}, indent=2, sort_keys=True))
