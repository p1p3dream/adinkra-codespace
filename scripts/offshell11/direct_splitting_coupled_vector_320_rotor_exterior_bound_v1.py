#!/usr/bin/env python3
"""Exact t-adic valuation distribution of the regular exterior frame adapter."""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SPINOR = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_rotor_pair_smith_v1.json"
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_rotor_exterior_bound_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    source = json.loads(SPINOR.read_text())
    assert source["passed"]
    assert source["full_spinor_rotor_smith_valuations"] == [0] * 16 + [1] * 16
    degrees = []
    aggregate = [0] * 17
    for degree in range(33):
        counts = []
        for valuation in range(17):
            nonsingular = degree - valuation
            count = (math.comb(16, valuation) * math.comb(16, nonsingular)
                     if 0 <= nonsingular <= 16 else 0)
            counts.append(count)
            aggregate[valuation] += count
        assert sum(counts) == math.comb(32, degree)
        degrees.append({"theta_degree": degree,
                        "valuation_multiplicities": counts,
                        "maximum_valuation": max(i for i, n in enumerate(counts) if n)})
    assert aggregate == [math.comb(16, v) * (1 << 16)
                         for v in range(17)]
    assert sum(aggregate) == 1 << 32
    result = {
        "schema": "coupled-vector-320-rotor-exterior-bound-v1",
        "passed": True,
        "regular_superfield_dimension": 1 << 32,
        "theta_degree_blocks": degrees,
        "aggregate_valuation_multiplicities": aggregate,
        "maximum_polynomial_frame_valuation": 16,
        "maximum_inverse_frame_pole_order_in_t": 16,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SPINOR, Path(__file__))},
        "boundary": "Exterior-power Smith distribution of the unnormalized spinor frame adapter only. Source tensor adapters, physical derivative normalization, coupled kernel saturation, filtered image and null low-type lattice are not bounded by this result alone.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT), "max_pole_t": 16,
                      "dimension": 1 << 32}))


if __name__ == "__main__":
    main()
