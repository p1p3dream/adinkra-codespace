#!/usr/bin/env python3
"""Independent Fraction nullspace/image-rank replay after grade-twelve h13."""
from __future__ import annotations

import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
STEM = "actual-image-curvature-fourform-grade12-"
PRIMARY = P06 / f"{STEM}post-h13-normalized-nonnull-image-rank.json"
FULL = P06 / f"{STEM}full29-stream-rank.json"
OUT = P06 / f"{STEM}post-h13-normalized-nonnull-image-independent-audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(name):
    path = P06 / f"{STEM}{name}.json"
    data = json.loads(path.read_text())
    assert data["passed"], name
    return data


def row(entry, names):
    values = entry["source_values"]
    return [int(values.get(name, 0)) for name in names]


def kernel(rows, width):
    matrix = [[Fraction(value) for value in line] for line in rows]
    pivots = []
    current = 0
    for column in range(width):
        pivot = next((i for i in range(current, len(matrix)) if matrix[i][column]), None)
        if pivot is None:
            continue
        matrix[current], matrix[pivot] = matrix[pivot], matrix[current]
        scale = matrix[current][column]
        matrix[current] = [x/scale for x in matrix[current]]
        for i in range(len(matrix)):
            if i == current or not matrix[i][column]:
                continue
            factor = matrix[i][column]
            matrix[i] = [a-factor*b for a, b in zip(matrix[i], matrix[current])]
        pivots.append(column)
        current += 1
        if current == len(matrix):
            break
    free = [j for j in range(width) if j not in pivots]
    basis = []
    for j in free:
        vector = [Fraction(0) for _ in range(width)]
        vector[j] = 1
        for i, pivot in enumerate(pivots):
            vector[pivot] = -matrix[i][j]
        denominator = math.lcm(*(x.denominator for x in vector))
        integers = [int(denominator*x) for x in vector]
        divisor = math.gcd(*integers)
        basis.append([x//divisor for x in integers])
    assert all(sum(x*y for x, y in zip(line, vector)) == 0
               for line in rows for vector in basis)
    return basis


def rank(rows, width):
    return width-len(kernel(rows, width))


def main():
    primary = json.loads(PRIMARY.read_text())
    full = json.loads(FULL.read_text())
    assert primary["passed"] and full["passed"]
    for path, expected in primary["input_sha256"].items():
        assert sha(ROOT/path) == expected
    names = full["ordered_columns"]
    assert len(names) == 29
    h3 = read("h3-six-source-dual-target-preflight")["rows"]
    h5 = read("h5-seven-source-dual-target-preflight")["rows"]
    h7 = read("h7-twelve-source-dual-target-preflight")["rows"]
    h9 = read("h9-fourteen-source-dual-target-preflight")["rows"]
    h11 = read("h11-twelve-source-dual-target-preflight")["rows"]
    h11more = read("h11-additional-source-dual-target-preflight")["rows"]
    h13 = read("h13-thirteen-source-dual-target-preflight")["rows"]
    h13more = read("h13-additional-source-dual-target-preflight")["rows"]
    assert read("h13-third-row-independent-audit")["necessary_remaining_dimension"] == 5
    outputs = {}
    for branch in ("plus", "minus"):
        source = full["branches"][branch]
        witnesses = [list(map(int, witness["row"])) for witness in source["image_witnesses"]]
        assert len(witnesses) == 4 and all(len(x) == 29 for x in witnesses)
        c_basis = source["C_integer_kernel_basis"]
        assert len(c_basis) == 26
        assert rank([[sum(a*b for a,b in zip(w,v)) for v in c_basis]
                     for w in witnesses], 26) == 4
        equations = [list(map(int, entry["row"])) for entry in source["C_witnesses"]]
        assert len(equations) == 3
        for i in (26, 27, 28):
            unit = [0]*29
            unit[i] = 1
            equations.append(unit)
        targets = (h3[:4]+h5[:3]+h7[:2]+h9[:2]+[h11[1], h11more[0], h11more[2], h11more[3],
                                               h13[2], h13more[0], h13more[1]])
        equations += [row(entry, names) for entry in targets]
        basis = kernel(equations, 29)
        assert len(basis) == 5
        image_rows = [[sum(a*b for a,b in zip(witness, vector)) for vector in basis]
                      for witness in witnesses]
        image_rank = rank(image_rows, 5)
        assert image_rank == 3
        assert image_rows[0] == [0]*5
        outputs[branch] = {"post_h13_source_dimension": len(basis),
                           "image_rank": image_rank,
                           "image_kernel_dimension": len(basis)-image_rank,
                           "basis_supports": [sum(x != 0 for x in vector) for vector in basis],
                           "projected_witness_rows": [[str(x) for x in line] for line in image_rows]}
    report = {
        "schema": "p06-grade12-post-h13-normalized-nonnull-image-independent-audit-v1",
        "passed": True,
        "branches": outputs,
        "primary_sha256": sha(PRIMARY),
        "scope": "Exact Fraction replay of the five-dimensional post-h13 source residual and normalized-nonnull longitudinal120 Fhat image rank three at p=z. Not an h15 null selector or O-integral image statement.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
