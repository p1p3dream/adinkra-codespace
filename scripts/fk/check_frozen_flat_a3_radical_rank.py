#!/usr/bin/env python3
"""Exact degree-resolved null radical ranks via the pinned XOR block structure."""
import argparse
import ctypes as ctype
from itertools import combinations
import hashlib
import json
from pathlib import Path

import numpy as np

from check_frozen_flat_a3_injectivity import PIN

V = range(2, 11)
PAIRS = tuple(combinations(V, 2))
PRIMES = (65537, 131071)


def make_masks(degree):
    return [(sum(1 << x for x in bits), xor(bits))
            for bits in combinations(range(16), degree)]


def xor(bits):
    out = 0
    for b in bits:
        out ^= b
    return out


def blocks(gamma, degree):
    shift = []
    for entries in gamma:
        x, = {s ^ t for s, (t, _) in enumerate(entries)}
        shift.append(x)
    assert all(shift[a] < 16 for a in V)
    assert shift[0] == shift[1] == 17
    pslash = []
    for s in range(16):
        assert gamma[0][s] == gamma[1][s]
        t, sign = gamma[0][s]
        assert t == (16 | (s ^ 1))
        assert sign in (-1, 1)
        pslash.append((t, sign))
    outputs = make_masks(degree + 1)
    inputs = make_masks(degree)
    for weight in range(16):
        rows = {(i, m): j for j, (i, m) in enumerate(
            (i, m) for i in V for m, _ in outputs)}
        cols = [(a, b, m) for a, b in PAIRS for m, xm in inputs
                if weight == (xm ^ 1 ^ shift[a] ^ shift[b])]
        mat = np.zeros((len(rows), len(cols)), dtype=np.int8)
        for col, (a, b, m) in enumerate(cols):
            for s, (t, psg) in enumerate(pslash):
                bit = 1 << s
                if m & bit:
                    continue
                output = m | bit
                orient = psg * (-1 if (m & (bit - 1)).bit_count() % 2 else 1)
                for i, j, wedge_sign in ((b, a, 1), (a, b, -1)):
                    u, sg = gamma[j][t]
                    assert weight == (xor(k for k in range(16) if output >> k & 1)
                                      ^ (u & 15) ^ shift[i])
                    cell = (rows[i, output], col)
                    assert not mat[cell]
                    mat[cell] = wedge_sign * orient * sg
        yield weight, mat


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('fixture', type=Path)
    p.add_argument('flint_wrapper', type=Path)
    p.add_argument('output', type=Path)
    p.add_argument('degree', type=int, nargs='+')
    a = p.parse_args()
    raw = a.fixture.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == PIN
    fixture = json.loads(raw)
    bracket = fixture['translation_i_coefficients']
    assert all(sum(bracket[i][j][:2]) == 2*int(i == j and i >= 16)
               for i in range(32) for j in range(32))
    lib = ctype.CDLL(str(a.flint_wrapper))
    rank = lib.frozen_flat_a3_modrank
    rank.argtypes = [ctype.c_void_p, ctype.c_long, ctype.c_long, ctype.c_ulong]
    rank.restype = ctype.c_long
    per_degree = []
    for degree in a.degree:
        rows = cols = guaranteed = 0
        block_records = []
        for u, m in blocks(fixture['gamma_columns'], degree):
            r, k = m.shape
            rr = [rank(m.ctypes.data, r, k, p) for p in PRIMES]
            assert rr[0] == rr[1], (degree, u, rr)
            rows += r
            cols += k
            guaranteed += rr[0]
            block_records.append({'xor': u, 'rows': r, 'columns': k,
                                  'nonzeros': int(np.count_nonzero(m)),
                                  'int8_matrix_sha256': hashlib.sha256(m.tobytes()).hexdigest(),
                                  'modular_ranks': dict(zip(PRIMES, rr))})
        from math import comb
        assert rows == 144 * comb(16, degree+1) and cols == 36 * comb(16, degree)
        exact = all(max(x['modular_ranks'].values()) == min(x['rows'],x['columns']) for x in block_records)
        record = {'radical_degree': degree, 'rows': rows, 'columns': cols,
                  'rank_lower_bound': guaranteed, 'rank_exact_by_block_saturation': exact,
                  'block_receipts': block_records}
        if exact:
            record['kernel_dimension_per_active_coefficient'] = cols-guaranteed
        per_degree.append(record)
        print(degree, 'rank', guaranteed, 'rows', rows, 'cols', cols, 'exact', exact, flush=True)
        a.output.write_text(json.dumps({'schema': '11d-null-flat-A3-radical-wedge-rank-v1',
                                        'fixture_sha256': PIN, 'degrees': per_degree}, indent=2) + '\n')


if __name__ == "__main__":
    main()
