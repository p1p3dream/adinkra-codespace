#!/usr/bin/env python3
"""Exact Pauli-label certificate for nondegenerate complex Clifford sizes."""
import hashlib
import json


def binary_rank(rows, width):
    pivots = {}
    for source in rows:
        row = source
        while row:
            bit = row.bit_length() - 1
            if bit in pivots:
                row ^= pivots[bit]
            else:
                pivots[bit] = row
                break
    assert all(0 <= bit < width for bit in pivots)
    return len(pivots)


def certificate(n):
    assert n % 2 == 0
    m = n // 2
    labels = []
    for j in range(m):
        x = 1 << j
        labels.extend([(x, x - 1), (x, (x << 1) - 1)])
    checks = 0
    for i, (xi, zi) in enumerate(labels):
        for j, (xj, zj) in enumerate(labels):
            pairing = ((xi & zj).bit_count() + (zi & xj).bit_count()) & 1
            assert pairing == (i != j), (n, i, j)
            checks += 1
    rows = [x | (z << m) for x, z in labels]
    rank = binary_rank(rows, n)
    assert rank == n
    # Full binary-label rank makes all 2^n Clifford words distinct Pauli
    # labels. The Pauli labels are trace-orthogonal, so the image has
    # dimension 2^n, equal to Mat_(2^m)(C).
    return {
        'charges': n,
        'pauli_qubits': m,
        'generator_label_rank_f2': rank,
        'ordered_anticommutation_checks': checks,
        'clifford_basis_words': 1 << n,
        'matrix_dimension': 1 << m,
        'matrix_algebra_dimension': 1 << n,
        'graded_even_dimension': 1 << (m - 1),
        'graded_odd_dimension': 1 << (m - 1),
        'generator_label_sha256': hashlib.sha256(
            json.dumps(labels, separators=(',', ':')).encode()).hexdigest(),
    }


result = {
    'schema': 'offshell11-clifford-size-controls-v1',
    'field': 'complex, nondegenerate symmetric bilinear',
    'cases': [certificate(n) for n in (4, 16, 32)],
    'scope': 'algebraic dimension controls, not a candidate field or gauge representation',
}
print(json.dumps(result, indent=2, sort_keys=True))
