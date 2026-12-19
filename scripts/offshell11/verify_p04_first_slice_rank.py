#!/usr/bin/env python3
"""Exact small-block nullspace certificate for the first Euler-defect slice."""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import reduce
from math import gcd, lcm
from pathlib import Path
import hashlib
import json
import struct

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'docs/11d-offshell-work/P04/first-slice-20261030'
EXPECTED_SHA = '016737351f55f942b4a428fcbbbe7cfc0043d0df37d6c3a523777f46e07497d4'


def rref(rows, ncol):
    a = [[Fraction(x) for x in row] for row in rows]
    pivots = []
    rank = 0
    for col in range(ncol):
        pivot = next((i for i in range(rank, len(a)) if a[i][col]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        scale = a[rank][col]
        a[rank] = [x / scale for x in a[rank]]
        for i in range(len(a)):
            if i != rank and a[i][col]:
                factor = a[i][col]
                a[i] = [x - factor * y for x, y in zip(a[i], a[rank])]
        pivots.append(col)
        rank += 1
        if rank == len(a):
            break
    return a, pivots


def main():
    data = (BASE / 'p04-defect.bin').read_bytes()
    assert len(data) == 352 * 352 * 4
    assert hashlib.sha256(data).hexdigest() == EXPECTED_SHA
    values = struct.unpack('<' + 'i' * (352 * 352), data)
    a = [[values[(r + 32) * 352 + c + 32] for c in range(320)] for r in range(320)]
    assert not any(values[(r + 32) * 352 + c] for r in range(320) for c in range(32))
    parent = list(range(640))

    def root(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for r, row in enumerate(a):
        for c, value in enumerate(row):
            if value:
                parent[root(320 + c)] = root(r)
    components = defaultdict(lambda: [[], []])
    for r in range(320):
        components[root(r)][0].append(r)
    for c in range(320):
        components[root(320 + c)][1].append(c)
    basis = []
    summaries = []
    for rows, cols in sorted(components.values(), key=lambda rc: (rc[0], rc[1])):
        matrix = [[a[r][c] for c in cols] for r in rows]
        reduced, pivots = rref(matrix, len(cols))
        free = [c for c in range(len(cols)) if c not in pivots]
        summaries.append({'rows': len(rows), 'columns': len(cols), 'rank': len(pivots)})
        for free_col in free:
            vector = [Fraction(0) for _ in cols]
            vector[free_col] = Fraction(1)
            for pivot_row, pivot_col in enumerate(pivots):
                vector[pivot_col] = -reduced[pivot_row][free_col]
            denominator = reduce(lcm, (v.denominator for v in vector), 1)
            integers = [int(v * denominator) for v in vector]
            common = reduce(gcd, (abs(v) for v in integers), 0)
            integers = [v // common for v in integers]
            if integers[free_col] < 0:
                integers = [-v for v in integers]
            basis.append({'free_column': cols[free_col],
                          'terms': [[cols[c], v] for c, v in enumerate(integers) if v]})
    assert len(basis) == 175
    free_columns = [v['free_column'] for v in basis]
    assert len(set(free_columns)) == 175
    for vector in basis:
        terms = dict(vector['terms'])
        assert terms[vector['free_column']] > 0
        assert all(not terms.get(c, 0) for c in free_columns if c != vector['free_column'])
        for row in a:
            assert sum(row[c] * v for c, v in vector['terms']) == 0
    rank = sum(s['rank'] for s in summaries)
    assert rank == 145
    assert rank + len(basis) == 320
    receipt = {'schema': 'offshell11-p04-first-slice-exact-rank-v1',
               'input_sha256': EXPECTED_SHA, 'matrix': 'D[32:352,32:352]',
               'component_count': len(summaries),
               'component_max_rows': max(s['rows'] for s in summaries),
               'component_max_columns': max(s['columns'] for s in summaries),
               'component_rank_histogram': [
                   {'rows': rows, 'columns': cols, 'rank': rank_, 'count': count}
                   for (rows, cols, rank_), count in sorted(Counter(
                       (s['rows'], s['columns'], s['rank']) for s in summaries).items())],
               'rational_rank_upper': rank,
               'kernel_dimension': len(basis),
               'kernel_basis': basis,
               'certificate': 'Each integer vector is annihilated by every exact matrix row; distinct free columns form a diagonal pivot submatrix, proving independence. Modular rank 145 supplies the matching lower bound.'}
    packed = bytearray(175 * 320)
    for vector_index, vector in enumerate(basis):
        for column, value in vector['terms']:
            assert -128 <= value <= 127
            packed[vector_index * 320 + column] = value & 255
    (BASE / 'kernel-basis-i8.bin').write_bytes(packed)
    receipt['kernel_basis_i8_sha256'] = hashlib.sha256(packed).hexdigest()
    (BASE / 'exact-rank.json').write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(json.dumps({k: v for k, v in receipt.items() if k != 'kernel_basis'}, sort_keys=True))


if __name__ == '__main__':
    main()
