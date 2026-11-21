#!/usr/bin/env python3
"""Exact generic-nonnull Weyl/scalar metric quotient rank screen."""

from itertools import combinations, combinations_with_replacement
from pathlib import Path
import hashlib
import json
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P06/weyl-scalar-nonnull-injectivity.json"
N = 11
ETA = np.array([-1] + [1] * 10, dtype=np.int64)
MOMENTUM = np.zeros(N, dtype=np.int64)
MOMENTUM[0] = 1
PAIRS = list(combinations(range(N), 2))
SPATIAL_PAIRS = list(combinations_with_replacement(range(1, N), 2))


def images(h, ricci_coefficient=-10):
    def riemann(a, b, c, d):
        p = MOMENTUM
        return (p[a] * p[c] * h[b, d] - p[a] * p[d] * h[b, c]
                - p[b] * p[c] * h[a, d] + p[b] * p[d] * h[a, c])

    ricci = np.array([
        [sum(ETA[a] * riemann(a, b, a, d) for a in range(N)) for d in range(N)]
        for b in range(N)
    ], dtype=np.int64)
    scalar = int(sum(ETA[a] * ricci[a, a] for a in range(N)))
    raw, weyl = [], []
    for pair_index, (a, b) in enumerate(PAIRS):
        for c, d in PAIRS[pair_index:]:
            metric_ricci = (
                int(a == c) * ETA[a] * ricci[b, d]
                - int(a == d) * ETA[a] * ricci[b, c]
                - int(b == c) * ETA[b] * ricci[a, d]
                + int(b == d) * ETA[b] * ricci[a, c]
            )
            metric_pair = (int(a == c) * int(b == d) * ETA[a] * ETA[b]
                           - int(a == d) * int(b == c) * ETA[a] * ETA[b])
            value = int(riemann(a, b, c, d))
            raw.append(value)
            # 90*C = 90*R - 10*(g wedge Ricci) + scalar*(g wedge g).
            weyl.append(int(90 * value + ricci_coefficient * metric_ricci + scalar * metric_pair))
    return scalar, np.array(raw, dtype=np.int64), np.array(weyl, dtype=np.int64)


def rank_mod(matrix, prime):
    data = matrix.copy() % prime
    rank = 0
    for column in range(data.shape[1]):
        choices = np.flatnonzero(data[rank:, column])
        if not len(choices):
            continue
        pivot = rank + int(choices[0])
        if pivot != rank:
            data[[rank, pivot]] = data[[pivot, rank]]
        data[rank] = (data[rank] * pow(int(data[rank, column]), -1, prime)) % prime
        below = np.flatnonzero(data[rank + 1:, column]) + rank + 1
        if len(below):
            data[below] = (data[below] - data[below, column, None] * data[rank]) % prime
        rank += 1
        if rank == data.shape[0]:
            break
    return rank


def main():
    assert len(PAIRS) == 55 and len(SPATIAL_PAIRS) == 55
    gauge_residuals = []
    for gauge_axis in range(N):
        h = np.zeros((N, N), dtype=np.int64)
        h[0, gauge_axis] += 1
        h[gauge_axis, 0] += 1
        scalar, raw, weyl = images(h)
        assert scalar == 0 and not np.any(raw) and not np.any(weyl)
        gauge_residuals.append({"gauge_axis": gauge_axis, "weyl_nonzero": 0, "scalar": 0})
    raw_columns, weyl_columns, mutated_columns, scalar_row = [], [], [], []
    for a, b in SPATIAL_PAIRS:
        h = np.zeros((N, N), dtype=np.int64)
        h[a, b] = 1
        h[b, a] = 1
        scalar, raw, weyl = images(h)
        _, _, mutated = images(h, ricci_coefficient=-9)
        raw_columns.append(raw)
        weyl_columns.append(weyl)
        mutated_columns.append(mutated)
        scalar_row.append(scalar)
    raw_matrix = np.stack(raw_columns, axis=1)
    weyl_matrix = np.stack(weyl_columns, axis=1)
    mutant_matrix = np.stack(mutated_columns, axis=1)
    scalar_matrix = np.array(scalar_row, dtype=np.int64)[None, :]
    combined_matrix = np.vstack((weyl_matrix, scalar_matrix))
    assert raw_matrix.shape == weyl_matrix.shape == (1540, 55)
    conformal = np.array([int(a == b) for a, b in SPATIAL_PAIRS], dtype=np.int64)
    assert np.any(conformal)
    assert not np.any(weyl_matrix @ conformal)
    assert int((scalar_matrix @ conformal).item()) == -20
    mutated_conformal = mutant_matrix @ conformal
    assert np.any(mutated_conformal)
    ranks = []
    for prime in (65521, 65519):
        row = {
            "prime": prime,
            "riemann": rank_mod(raw_matrix, prime),
            "weyl": rank_mod(weyl_matrix, prime),
            "weyl_plus_scalar": rank_mod(combined_matrix, prime),
            "weyl_with_wrong_ricci_coefficient": rank_mod(mutant_matrix, prime),
        }
        assert row == {"prime": prime, "riemann": 55, "weyl": 54,
                       "weyl_plus_scalar": 55, "weyl_with_wrong_ricci_coefficient": 55}
        ranks.append(row)
    receipt = {
        "schema": "offshell11-p06-weyl-scalar-nonnull-injectivity-v1",
        "momentum": "p=e0, p^2=-1, eta=diag(-,+,...,+)",
        "source": "symmetric metric 66 modulo 11 independent p sym xi gauge directions",
        "quotient_basis": "h_ij, 1<=i<=j<=10, diagonal coefficient 1 and off-diagonal symmetric coefficient 1",
        "quotient_dimension": 55,
        "curvature_rows": "upper triangular of ordered pair-index R_ab|cd, 55*56/2=1540",
        "weyl_numerator": "90*C=90*R-10*(g wedge Ricci)+scalar*(g wedge g)",
        "matrix_ranks_mod_primes": ranks,
        "exact_rational_ranks": {"riemann": 55, "weyl": 54, "weyl_plus_scalar": 55},
        "weyl_kernel_witness": "spatial conformal h_ij=delta_ij",
        "weyl_kernel_witness_scalar_curvature": -20,
        "all_11_gauge_columns_zero": gauge_residuals,
        "mutation": {
            "wrong_ricci_coefficient": -9,
            "mutated_conformal_nonzero_rows": int(np.count_nonzero(mutated_conformal)),
            "mutated_weyl_rank": 55,
            "deleting_scalar_row_reverts_rank_to": 54,
        },
        "weyl_matrix_row_major_int32_sha256": hashlib.sha256(weyl_matrix.astype("<i4").tobytes()).hexdigest(),
        "scalar_row_int32_sha256": hashlib.sha256(scalar_matrix.astype("<i4").tobytes()).hexdigest(),
        "boundary": "Injective only for abstract ambient Weyl1144 plus scalar1 curvature target at generic non-null p=e0. No map into actual constrained rank120 image or recovery of the metric potential is proved.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(OUT)
    print(json.dumps({"ranks": ranks, "scalar_on_conformal": -20,
                      "mutated_conformal_rows": int(np.count_nonzero(mutated_conformal))}, indent=2))


if __name__ == "__main__":
    main()
