#!/usr/bin/env python3
"""Independent exact recovery of the bounded 11D ten-arrow commutant."""
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "results/constrained_construction_20010_shared_centralizer_v1/normal.json"
SEAL = ROOT / "results/constrained_construction_20010_shared_centralizer_v1/sealed_report.json"
OUT = ROOT / "results/direct_splitting_multiplicity_recovery_20261031/receipt.json"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def equations(grams):
    g, ha, hb, cross = [
        [block[5 * i:5 * i + 5] for i in range(5)] for block in grams
    ]
    # The stored matrices use 5-stride padding, but only the indicated blocks
    # are live. Source variables are a,b,X[4,4],Z[4,4].
    rows = []
    for left in (g, ha, hb):
        for i in range(4):
            for j in range(4):
                row = [0] * 34
                for k in range(4):
                    if left is g:
                        row[2 + 4 * k + j] += left[i][k]
                        row[18 + 4 * i + k] -= left[k][j]
                    else:
                        row[18 + 4 * i + k] += left[k][j]
                        row[2 + 4 * k + j] -= left[i][k]
                rows.append(row)
    for i in range(5):
        for j in range(4):
            row = [0] * 34
            row[0 if i < 2 else 1] += cross[i][j]
            for k in range(4):
                row[2 + 4 * k + j] -= cross[i][k]
            rows.append(row)
    for i in range(4):
        for j in range(5):
            row = [0] * 34
            row[0 if j < 2 else 1] -= cross[j][i]
            for k in range(4):
                row[18 + 4 * i + k] += cross[j][k]
            rows.append(row)
    assert len(rows) == 88
    return rows


def rank_mod(rows, prime):
    a = [[x % prime for x in row] for row in rows]
    rank = 0
    for col in range(len(a[0])):
        pivot = next((i for i in range(rank, len(a)) if a[i][col]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        inv = pow(a[rank][col], -1, prime)
        a[rank] = [(v * inv) % prime for v in a[rank]]
        for i in range(rank + 1, len(a)):
            factor = a[i][col]
            if factor:
                a[i] = [(u - factor * v) % prime for u, v in zip(a[i], a[rank])]
        rank += 1
    return rank


def main():
    source = json.loads(SOURCE.read_text())
    seal = json.loads(SEAL.read_text())
    assert seal["passed"] and source["passed"]
    assert digest(SEAL) == "064c1e65eb0bf6c933ca6af8dcb6f2e13bf2b2eb302ed36315a49366bff56fd6"
    matrix = equations(source["grams"])
    identity = [1, 1] + [int(i == j) for i in range(4) for j in range(4)] * 2
    assert all(sum(x * y for x, y in zip(row, identity)) == 0 for row in matrix)
    ranks = {str(p): rank_mod(matrix, p) for p in (2147483647, 65521, 65519)}
    assert all(value == 33 for value in ranks.values())
    # A nonzero modular 33-minor lower-bounds rational rank by 33; the
    # displayed exact integral identity upper-bounds it by 33.
    rank = 33
    mutation = identity[:]
    mutation[0] += 1
    residual = [sum(x * y for x, y in zip(row, mutation)) for row in matrix]
    assert sum(x != 0 for x in residual) == 4
    gram_rows = [[[block[5 * i + j] for j in range(n)] for i in range(m)]
                 for block, m, n in zip(source["grams"], (4, 4, 4, 5), (4, 4, 4, 4))]
    assert [rank_mod(rows, 65521) for rows in gram_rows] == [4, 3, 3, 3]
    result = {
        "schema": "direct-splitting-multiplicity-recovery-v1",
        "passed": True,
        "source_sha256": digest(SOURCE),
        "seal_sha256": digest(SEAL),
        "script_sha256": digest(Path(__file__)),
        "matrix_shape": [88, 34],
        "exact_rational_rank": rank,
        "exact_kernel_dimension": 1,
        "modular_rank_lower_bounds": ranks,
        "identity_kernel": True,
        "mutation_nonzero_rows": sum(x != 0 for x in residual),
        "gram_ranks": [4, 3, 3, 3],
        "scope": "Ten-arrow exterior multiplicity diagram only; not a constrained supercharge module or 11D irreducibility theorem.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": digest(OUT), "rank": rank}))


if __name__ == "__main__":
    main()
