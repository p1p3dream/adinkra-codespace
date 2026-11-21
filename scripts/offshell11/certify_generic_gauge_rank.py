#!/usr/bin/env python3
"""Exact sparse certificate for the formal 11D component gauge rank."""
import hashlib
import itertools
import json

D = 11
sym = list(itertools.combinations_with_replacement(range(D), 2))
pairs = list(itertools.combinations(range(D), 2))
triples = list(itertools.combinations(range(D), 3))
assert (len(sym), len(pairs), len(triples)) == (66, 55, 165)
si = {x: i for i, x in enumerate(sym)}
pi = {x: i for i, x in enumerate(pairs)}
ti = {x: i for i, x in enumerate(triples)}

# Entries are (field row, gauge column, momentum index, integer coefficient).
entries = []
for a, b in sym:
    row = si[a, b]
    entries.extend([(row, b, a, 1), (row, a, b, 1)])
for a, b, c in triples:
    row = 66 + ti[a, b, c]
    entries.extend([
        (row, 11 + pi[b, c], a, 1),
        (row, 11 + pi[a, c], b, -1),
        (row, 11 + pi[a, b], c, 1),
    ])
for a in range(D):
    for s in range(32):
        entries.append((231 + 32 * a + s, 66 + s, a, 1))

# Combine duplicate metric-diagonal entries and sort. This is a formal
# Q[p_0,...,p_10] matrix, not a Fourier-transformed source equation.
poly = {}
for row, col, axis, value in entries:
    key = (row, col, axis)
    poly[key] = poly.get(key, 0) + value
poly = {key: val for key, val in poly.items() if val}
assert len(poly) == 121 + 495 + 352

# At p=e_0, only these 88 independent rows/columns remain.
pivots = [(si[0, i], i, 2 if i == 0 else 1) for i in range(D)]
pivots += [
    (66 + ti[0, i, j], 11 + pi[i, j], 1)
    for i, j in itertools.combinations(range(1, D), 2)
]
pivots += [(231 + s, 66 + s, 1) for s in range(32)]
assert len(pivots) == 88
slice0 = {(r, c): v for (r, c, axis), v in poly.items() if axis == 0}
assert len(slice0) == 88 and slice0 == {(r, c): v for r, c, v in pivots}

# Ten polynomial two-form kernel columns: Lambda=p wedge e_i, i=1..10.
# The 3-form image is p wedge p wedge e_i and must vanish coefficientwise.
# Expand quadratic terms as symmetric monomial tuples (min(a,b),max(a,b)).
zero_checks = 0
sign_mutation_detected = False
for i in range(1, D):
    lam = {}
    for a, b in pairs:
        if b == i:
            lam[a, b] = {a: 1}
        elif a == i:
            lam[a, b] = {b: -1}
    assert len(lam) == D - 1
    for a, b, c in triples:
        out = {}
        for axis, sign, pair in [(a, 1, (b, c)), (b, -1, (a, c)), (c, 1, (a, b))]:
            for other_axis, coefficient in lam.get(pair, {}).items():
                monomial = tuple(sorted((axis, other_axis)))
                out[monomial] = out.get(monomial, 0) + sign * coefficient
        assert all(v == 0 for v in out.values()), (i, (a, b, c), out)
        zero_checks += 1
        if i == 2 and (a, b, c) == (0, 1, 2):
            mutated = {}
            for axis, sign, pair in [(a, 1, (b, c)), (b, 1, (a, c)), (c, 1, (a, b))]:
                for other_axis, coefficient in lam.get(pair, {}).items():
                    monomial = tuple(sorted((axis, other_axis)))
                    mutated[monomial] = mutated.get(monomial, 0) + sign * coefficient
            sign_mutation_detected = any(v != 0 for v in mutated.values())
assert sign_mutation_detected

canonical = json.dumps(
    [[*key, val] for key, val in sorted(poly.items())], separators=(',', ':')
).encode()
receipt = {
    'schema': 'offshell11-generic-gauge-rank-v1',
    'ring': 'Q[p0,...,p10], unreduced',
    'field_dimensions': {'bosons': 231, 'fermions': 352},
    'gauge_dimensions': {'vector': 11, 'two_form': 55, 'spinor': 32},
    'formal_matrix_shape': [583, 98],
    'formal_nonzero_coefficients': len(poly),
    'formal_matrix_sha256': hashlib.sha256(canonical).hexdigest(),
    'evaluation': {'p': [1] + [0] * 10, 'nonzero_entries': len(slice0),
                   'pivot_count': len(pivots), 'pivot_determinant': 2},
    'two_form_kernel': {'polynomial_columns': 10,
                        'quadratic_zero_entry_checks': zero_checks,
                        'middle_sign_mutation_detected': sign_mutation_detected,
                        'independent_when_p0_nonzero': True},
    'generic_ranks': {'metric': 11, 'three_form': 45, 'gravitino': 32, 'total': 88},
    'generic_quotient_dimensions': {'bosons': 175, 'fermions': 320, 'total': 495},
    'scope': 'internal formal component gauge map only; no supercharge descent or off-shell closure certified',
}
print(json.dumps(receipt, indent=2, sort_keys=True))
