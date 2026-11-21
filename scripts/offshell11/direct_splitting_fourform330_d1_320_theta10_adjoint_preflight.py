#!/usr/bin/env python3
"""Preflight external lowering-word operator lengths for adjoint theta10 contraction."""
import itertools
from collections import deque
from fractions import Fraction

import direct_splitting_fourform330_d1_320_theta4_lowering as lower


def subtract(out, old, factor):
    for key, value in old.items():
        value = out.get(key, 0) - factor * value
        if value:
            out[key] = value
        else:
            out.pop(key, None)


def basis(label):
    length = lower.LENGTHS[label]
    queue = deque([({tuple(range(length)): Fraction(1)}, {(): Fraction(1)})])
    pivots = {}
    dependent = 0
    while queue:
        external, words = queue.popleft()
        e = dict(external)
        w = dict(words)
        while e:
            pivot = min(e)
            old = pivots.get(pivot)
            if old is None:
                break
            scale = e[pivot]
            subtract(e, old[0], scale)
            subtract(w, old[1], scale)
        if not e:
            dependent += 1
            continue
        pivot = min(e)
        scale = e[pivot]
        e = {key: value / scale for key, value in e.items()}
        w = {key: value / scale for key, value in w.items()}
        pivots[pivot] = (e, w)
        for root in range(4):
            nxt = lower.ext_lower(external, root)
            if nxt:
                queue.append((nxt, {path + (root,): value for path, value in words.items()}))
    expected = {'36': 36, '84': 84, '126': 126}[label]
    if len(pivots) != expected:
        raise AssertionError('external basis rank')
    standard = []
    for ext in itertools.combinations(range(9), length):
        e = {ext: Fraction(1)}
        w = {}
        while e:
            pivot = min(e)
            old = pivots[pivot]
            scale = e[pivot]
            subtract(e, old[0], scale)
            for path, value in old[1].items():
                w[path] = w.get(path, 0) + scale * value
                if not w[path]:
                    del w[path]
        standard.append(w)
    return standard, dependent


if __name__ == '__main__':
    for label in ('36', '84', '126'):
        standard, dependent = basis(label)
        print(label, 'dimension', len(standard), 'dependent', dependent,
              'word count', sum(map(len, standard)),
              'max words', max(map(len, standard)),
              'max depth', max(len(path) for row in standard for path in row),
              'all denominators', sorted({x.denominator for row in standard for x in row.values()}))
