#!/usr/bin/env python3
"""Exact degree-zero/one gauge-descending bridge gate for old 11D fields."""

from itertools import combinations, combinations_with_replacement
from pathlib import Path
import hashlib
import json
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P06/low-degree-old-image-bridge-gate.json"
P04 = ROOT / "docs/11d-offshell-work/P04/charge-channels-20261030/final-degree1-quotient.json"
P06 = ROOT / "docs/11d-offshell-work/P06/actual-two-constraint-rank120-image-screen.json"
N = 11


def rank_and_determinant_mod(matrix, prime):
    data = matrix.astype(np.int64).copy() % prime
    rank = 0
    determinant = 1
    for column in range(data.shape[1]):
        candidates = np.flatnonzero(data[rank:, column])
        if not len(candidates):
            determinant = 0
            continue
        pivot = rank + int(candidates[0])
        if pivot != rank:
            data[[rank, pivot]] = data[[pivot, rank]]
            determinant = -determinant
        value = int(data[rank, column])
        determinant = (determinant * value) % prime
        data[rank] = (data[rank] * pow(value, -1, prime)) % prime
        below = np.flatnonzero(data[rank + 1:, column]) + rank + 1
        if len(below):
            data[below] = (data[below] - data[below, column, None] * data[rank]) % prime
        rank += 1
        if rank == data.shape[0]:
            break
    return rank, determinant % prime


def main():
    metric_pairs = list(combinations_with_replacement(range(N), 2))
    pair_index = {pair: index for index, pair in enumerate(metric_pairs)}
    columns = N * len(metric_pairs)
    matrix = np.zeros((columns, columns), dtype=np.int16)
    for momentum_axis in range(N):
        for field_coordinate, (b, c) in enumerate(metric_pairs):
            column = momentum_axis * len(metric_pairs) + field_coordinate
            for gauge_momentum, gauge_parameter in ((b, c), (c, b)):
                momentum_monomial = tuple(sorted((momentum_axis, gauge_momentum)))
                row = gauge_parameter * len(metric_pairs) + pair_index[momentum_monomial]
                matrix[row, column] += 1
    assert matrix.shape == (726, 726)
    assert np.count_nonzero(matrix) == 1331
    rank_receipts = []
    for prime in (65521, 65519):
        rank, determinant = rank_and_determinant_mod(matrix, prime)
        assert rank == columns and determinant != 0
        rank_receipts.append({"prime": prime, "rank": rank, "determinant_mod_prime": determinant})
    mutated = matrix.copy()
    mutated[:, 0] = 0
    mutated_rank, mutated_determinant = rank_and_determinant_mod(mutated, 65521)
    assert mutated_rank == columns - 1 and mutated_determinant == 0

    # Varying p over coordinate vectors spans every old gauge image.
    metric_span = {tuple(sorted((a, b))) for a in range(N) for b in range(N)}
    threeform_span = {tuple(sorted((a, b, c)))
                      for a in range(N) for b, c in combinations(range(N), 2)
                      if len({a, b, c}) == 3}
    fermion_span = {(a, spinor) for a in range(N) for spinor in range(32)}
    assert len(metric_span) == 66
    assert len(threeform_span) == 165
    assert len(fermion_span) == 352
    p04 = json.loads(P04.read_text())
    p06 = json.loads(P06.read_text())
    assert p04["total_gauge_preserving_quotient_dimension"] == 20
    assert p06["size_gate_pass"] is True
    receipt = {
        "schema": "offshell11-p06-low-degree-old-image-bridge-gate-v1",
        "category": "momentum-polynomial, Lorentz-covariant or arbitrary coefficient maps from the original field presentation into a torsionfree target; gauge descent is required for every p; no inverse momentum or field equations",
        "source_fields": {"metric_symmetric2": 66, "threeform": 165, "vector_spinor": 352},
        "generic_field_gauge_quotient": {"bosonic": 175, "fermionic": 320},
        "degree_zero_gauge_span": {"metric": len(metric_span), "threeform": len(threeform_span), "vector_spinor": len(fermion_span)},
        "degree_zero_gauge_descending_hom_dimension_per_target_coordinate": 0,
        "degree_one_metric_matrix": {
            "rows": columns,
            "columns": columns,
            "nonzero_integer_entries": int(np.count_nonzero(matrix)),
            "row_major_int16_sha256": hashlib.sha256(matrix.astype("<i2", copy=False).tobytes()).hexdigest(),
            "ranks": rank_receipts,
            "one_zeroed_column_control_rank": mutated_rank,
        },
        "degree_one_metric_gauge_descending_hom_dimension_per_target_coordinate": 0,
        "minimum_degree_not_excluded_for_metric_retention": 2,
        "p04_frozen_degree_one_fermion_defect_quotient_dimension": 20,
        "p04_receipt_sha256": hashlib.sha256(P04.read_bytes()).hexdigest(),
        "rank120_size_gate_receipt_sha256": hashlib.sha256(P06.read_bytes()).hexdigest(),
        "scope": "Excludes any forward old-field-quotient to rank120-image map of degree <=1 that retains the metric class. Does not exclude degree >=2 curvature bridges, maps from the image to old fields, derivative-mixing constructions, equation kernels, or nonlocal maps. The P04 20-coordinate fermion defect is independent and not canceled by this gate.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(OUT)
    print(json.dumps(receipt["degree_one_metric_matrix"], indent=2))


if __name__ == "__main__":
    main()
