#!/usr/bin/env python3
"""Exact small-component rank controls for six GPU-exported defect blocks."""
from collections import Counter, defaultdict
from pathlib import Path
import hashlib
import json
import struct

from verify_p04_first_slice_rank import rref

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'docs/11d-offshell-work/P04/representatives-p0-20261030'
SOURCE = BASE / 'p04-representatives-p0.bin'
PAIRS = [0, 1, 2, 16, 17, 18]
EXPECTED_SHA = 'd3133d893acba903fcd94edf219ad713278c31117a10ca5fd69e75916e9f96a4'


def rank_block(matrix):
    parent = list(range(640))

    def root(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for r, row in enumerate(matrix):
        for c, value in enumerate(row):
            if value:
                parent[root(320 + c)] = root(r)
    groups = defaultdict(lambda: [[], []])
    for r in range(320):
        groups[root(r)][0].append(r)
    for c in range(320):
        groups[root(320 + c)][1].append(c)
    ranks = []
    for rows, cols in groups.values():
        assert len(rows) <= 10 and len(cols) <= 10
        block = [[matrix[r][c] for c in cols] for r in rows]
        _, pivots = rref(block, len(cols))
        ranks.append((len(rows), len(cols), len(pivots)))
    return sum(t[2] for t in ranks), Counter(ranks)


def main():
    data = SOURCE.read_bytes()
    assert hashlib.sha256(data).hexdigest() == EXPECTED_SHA
    assert len(data) == 6 * 352 * 352 * 4
    values = struct.unpack('<' + 'i' * (6 * 352 * 352), data)
    screen = json.loads((ROOT / 'docs/11d-offshell-work/P04/all-pairs-p0-20261030/p04-all-pairs-p0.json').read_text())['pair_data']
    results = []
    for rep, pair in enumerate(PAIRS):
        offset = rep * 352 * 352
        matrix = [[values[offset + (r + 32) * 352 + c + 32] for c in range(320)] for r in range(320)]
        nonzero = sum(value != 0 for row in matrix for value in row)
        boundary = sum(values[offset + (r + 32) * 352 + c] != 0 for r in range(320) for c in range(32))
        assert nonzero == screen[pair][2] and boundary == 0
        rank, histogram = rank_block(matrix)
        results.append({'pair_index': pair, 'quotient_nonzero': nonzero, 'rational_rank': rank,
                        'nullity': 320 - rank,
                        'component_histogram': [
                            {'rows': r, 'columns': c, 'rank': k, 'count': count}
                            for (r, c, k), count in sorted(histogram.items())]})
    assert [r['rational_rank'] for r in results] == [145, 70, 122, 262, 262, 258]
    receipt = {'schema': 'offshell11-p04-p0-representative-ranks-v1',
               'input_sha256': EXPECTED_SHA, 'scope': 'six selected p=e0 charge pairs, not a rank classification of all 528 pairs',
               'results': results}
    (BASE / 'representative-ranks.json').write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'pairs': PAIRS, 'ranks': [r['rational_rank'] for r in results]}, sort_keys=True))


if __name__ == '__main__':
    main()
