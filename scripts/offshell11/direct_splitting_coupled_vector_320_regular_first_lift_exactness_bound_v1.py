#!/usr/bin/env python3
"""Conservative integer exactness bound for first-lift complex accumulators."""

from __future__ import annotations

import gzip
import hashlib
import json
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
V = BASE / "coupled_vector_320_regular_first_lift_v_manifest_v1.json"
W = BASE / "coupled_vector_320_regular_first_lift_manifest_v1.json"
POLY = BASE / "coupled_vector_320_regular_first_lift_polynomial_v1.json"
OUT = BASE / "coupled_vector_320_regular_first_lift_exactness_bound_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    receipts = [json.loads(p.read_text()) for p in (V, W, POLY)]
    assert all(x["passed"] for x in receipts)
    rows = []
    payload_paths = []
    for receipt in receipts[:2]:
        path = ROOT / receipt["payload"]
        assert sha(path) == receipt["payload_sha256"]
        payload_paths.append(path)
        source = json.loads(gzip.decompress(path.read_bytes()))
        rows.append({"terms": len(source),
                     "sum_absolute_real_imaginary": sum(
                         abs(item[-2]) + abs(item[-1]) for item in source),
                     "max_absolute_component": max(
                         max(abs(item[-2]), abs(item[-1])) for item in source)})
    g, c, h = scalar.frame()
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual = [c @ matrix @ (-c) for matrix in gamma]
    max_coefficient = 0
    count = 0
    import itertools
    for axes in itertools.combinations(range(11), 4):
        _, raw = jet.matrices(gamma, c, metric, axes)
        projected, _ = jet.project(raw, dual, metric)
        max_coefficient = max(max_coefficient, *(
            int(max(np.max(abs(matrix.real)), np.max(abs(matrix.imag))))
            for matrix in projected))
        count += 1
    vector_raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
    for axis in range(11):
        vector_raw[axis] = c.astype(complex)
        projected, _ = jet.project(vector_raw, dual, metric)
        max_coefficient = max(max_coefficient, *(
            int(max(np.max(abs(matrix.real)), np.max(abs(matrix.imag))))
            for matrix in projected))
        vector_raw[axis] = np.zeros((32, 32), dtype=complex)
    # Each theta-four monomial has four nonzero contractions.  A source
    # coefficient enters any one target component at most four times.
    # The s=2 holdout uses V+4W at the common 5760 scale, the largest
    # magnitude among the checked s=2,-1 holdouts.
    source_sum = rows[0]["sum_absolute_real_imaginary"] + 4 * rows[1][
        "sum_absolute_real_imaginary"]
    bound = 4 * max_coefficient * source_sum
    assert bound < 1 << 53
    result = {
        "schema": "coupled-vector-320-regular-first-lift-exactness-bound-v1",
        "passed": True,
        "source_rows": rows,
        "form_axes_scanned": count,
        "max_projected_source_coefficient_component": max_coefficient,
        "max_source_component_sum_at_holdouts": source_sum,
        "conservative_accumulator_component_bound": bound,
        "binary64_exact_integer_limit": 1 << 53,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (V, W, POLY, *payload_paths,
                                      Path(jet.__file__), Path(scalar.__file__),
                                      Path(__file__))},
        "boundary": "This bounds the first-lift direct projected correction accumulators, not later recurrences or every intermediate matrix operation.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT), "bound": bound}))


if __name__ == "__main__":
    main()
