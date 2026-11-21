#!/usr/bin/env python3
"""Export invariant contraction patterns, without expanding spinor coefficients."""
import argparse
import hashlib
import json
import struct
from collections import Counter
from itertools import combinations, permutations, product
from pathlib import Path

from seal_vector_hook_fourform_gate import packed_gamma

# Four target A triples in the order of omitted indices from G_{0123}.
EDGES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))


def parity(xs):
    return (-1)**sum(x > y for i, x in enumerate(xs) for y in xs[i+1:])


def patterns(kind):
    for k in ((0, 3, 4, 7, 8, 11) if kind == 0 else (1,)):
        for l in range(12):
            for edges in product(range(min(k, l) + 1), range(2), range(4),
                                 range(2), range(4), range(2)):
                if tuple(sum(n for n, edge in zip(edges, EDGES) if v in edge)
                         for v in range(4)) == (k, l, 1, 3):
                    yield k, l, edges


def eta(v):
    return -1 if v == 0 else 1


def template(output, kind, edges):
    kl, kh, ka, lh, la, ha = edges
    terms = Counter()
    for a in permutations(output):
        for v in ((a[-1],) if ha else range(11)):
            for common in combinations(range(11), kl):
                k = list(common) + ([v] if kh else []) + list(a[:ka])
                l = list(common) + ([v] if lh else []) + list(a[ka:ka+la])
                if len(set(k)) < len(k) or len(set(l)) < len(l):
                    continue
                sign = parity(a) * parity(k) * parity(l) * (-1 if 0 in common else 1)
                if ha:
                    sign *= eta(v)
                terms[sum(1 << j for j in k), sum(1 << j for j in l), v,
                      11 if kind == 0 else k[0]] += sign
    return [(*args, coeff) for args, coeff in sorted(terms.items()) if coeff]


def generate(path):
    cases = []
    records = []
    for kind in (0, 1, 2):
        for k, l, edges in (patterns(kind) if kind != 2 else [(3, 0, ())]):
            offsets = [len(records)]
            for omit in range(4):
                out = tuple(v for v in range(4) if v != omit)
                if kind == 2:
                    records.append((sum(1 << a for a in out), 0, 11, 11, 1))
                else:
                    records.extend(template(out, kind, edges))
                offsets.append(len(records))
            cases.append({"kind": kind, "k": k, "l": l, "edges": edges, "offsets": offsets})
    assert [sum(c["kind"] == k for c in cases) for k in range(3)] == [51, 5, 1]
    packed = struct.pack("<2i", len(cases), len(records)) + packed_gamma()
    packed += b"".join(struct.pack("<6i", c["kind"], *c["offsets"]) for c in cases)
    packed += b"".join(struct.pack("<5i", *r) for r in records)
    path.write_bytes(packed)
    print(json.dumps({"cases": cases, "records": len(records),
                      "sha256": hashlib.sha256(packed).hexdigest()}, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    generate(parser.parse_args().output)
