#!/usr/bin/env python3
"""Compact exact obstruction to changing old Y within ten-copy irrep support."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from verify_p04_first_slice_rank import rref
import p04_aux_mixed_gauge_linear_screen as six
import p04_aux_all11_gauge_separator_screen as extra

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "hook_stf54_old_y_affine_separator.json"
SUPPORTED = six.FILES + [("form0", extra.FILES[0][2])]


def main():
    old = json.loads(six.FROZEN.read_text())
    rhs = [Fraction(int(x), 32) for group in old["groups"]
           for x in group["frozen_numerator_coordinates"]]
    columns = [[Fraction(x) for group in old["groups"] for x in group[key]]
               for key in ("gauge_left_coordinates", "gauge_right_coordinates")]
    hashes = {str(six.FROZEN.relative_to(ROOT)): hashlib.sha256(six.FROZEN.read_bytes()).hexdigest()}
    for name, rel in SUPPORTED:
        path = ROOT / rel
        data = json.loads(path.read_text())
        hashes[rel] = hashlib.sha256(path.read_bytes()).hexdigest()
        columns.extend([[Fraction(x) for group in data["groups"]
                         for x in group["candidate_coordinates"][q]]
                        for q in range(data["candidate_compositions"])])
    assert len(columns) == 82
    rows = [[column[i] for column in columns] for i in range(37)]
    solution = json.loads((BASE / "all11_gauge_solution.json").read_text())
    descriptors = solution["first_534_unsym_descriptors"][:2]
    for alpha, beta, eps, u, spin in descriptors:
        row = six.candidate_row(alpha, beta, eps, u, spin)
        row += extra.form_values(0, alpha, beta, eps, u, spin)
        rows.append([Fraction(x) for x in row])
        rhs.append(Fraction(0))
    assert len(rows) == 39
    functional = [Fraction(0)] * 82
    # Hook2 four Y-order columns in the original 70-column six-irrep block.
    functional[63] = functional[64] = 1
    functional[65] = -1
    transposed = [[rows[i][j] for i in range(39)] + [functional[j]]
                  for j in range(82)]
    reduced, pivots = rref(transposed, 40)
    assert 39 not in pivots
    weights = [Fraction(0)] * 39
    for i, pivot in enumerate(pivots):
        weights[pivot] = reduced[i][-1]
    assert [sum(weights[i] * rows[i][j] for i in range(39))
            for j in range(82)] == functional
    forced = sum(weights[i] * rhs[i] for i in range(39))
    assert forced == Fraction(21, 40)
    base_rank = len(rref(rows, 82)[1])
    assert len(rref(rows + [functional], 82)[1]) == base_rank
    assert len(rref([row + [target] for row, target in zip(rows, rhs)], 83)[1]) == base_rank
    assert len(rref([row + [target] for row, target in zip(rows + [functional], rhs + [0])], 83)[1]) == base_rank + 1
    # Direct frozen BF0 Y0 on the first STF54 parameter is
    # h_(2,10)=60*(c1+c2-c3), before any common denominator.
    boson_cell = 60 * forced
    assert boson_cell == Fraction(63, 2)
    assert sum(weights[i] * rhs[i] for i in range(39)) != 0
    result = {
        "passed": True,
        "candidate_columns": 82,
        "allowed_irreps": [name for name, _ in SUPPORTED],
        "old_old_rows": 37,
        "additional_old_gauge_rows": descriptors,
        "base_rank": base_rank,
        "rank_after_homogeneous_stf54_q_stability_row": base_rank,
        "augmented_rank_after_stf54_q_stability_row": base_rank + 1,
        "hook2_order_functional": {"q1": "1", "q2": "1", "q3": "-1"},
        "forced_functional_value": str(forced),
        "dual_separator_nonzero_weights": [[i, str(z)] for i, z in enumerate(weights) if z],
        "predicted_nongauge_metric_h_2_10": str(boson_cell),
        "mutation_control": {"replace_frozen_rhs_row0_plus_one_detected": weights[0] != 0},
        "scope": "Exact 39-row necessary linear screen in original ten-copy irrep support, allowing arbitrary product coefficients/copies in those seven types. It excludes an isolated STF54 hook gauge extension with frozen old BF and unchanged old boson gauge, even after varying old Y subject to these old-old and two original gauge equations. Correlated new gauge images, added irreps, compensators and changed old BF remain open.",
        "input_sha256": hashes,
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print({k: result[k] for k in ("candidate_columns", "base_rank", "forced_functional_value", "predicted_nongauge_metric_h_2_10")})


if __name__ == "__main__":
    main()
