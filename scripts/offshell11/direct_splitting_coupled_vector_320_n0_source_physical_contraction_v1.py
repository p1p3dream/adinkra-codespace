#!/usr/bin/env python3
"""Physical transverse form of both abstract degree-zero scalar source lines."""

from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_transverse_form_frame_join_v1 as bridge

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
FRAME = BASE / "coupled_vector_320_transverse_form_frame_join_v1.json"
SOURCE = BASE / "coupled_vector_320_morita_source_scalar_n0_v1.json"
OUT = BASE / "coupled_vector_320_n0_source_physical_contraction_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists()
    frame = json.loads(FRAME.read_text())
    source = json.loads(SOURCE.read_text())
    assert frame["passed"] and source["passed"] and len(source["basis"]) == 2
    n = np.array([[complex(*x) for x in row] for row in
                  frame["vector_inverse_numerator"]], dtype=np.complex128)
    w = bridge.wedge3(n)
    triples = list(itertools.combinations(range(9), 3))
    index = {triple: i for i, triple in enumerate(triples)}
    null_legs = []
    for line in source["basis"]:
        c = np.zeros((84, 84), dtype=np.complex128)
        legs = set()
        for kind, external, physical_kind, physical_axes, value in line:
            assert kind == "form" and physical_kind == "84"
            leg = tuple(axis for axis in external if axis >= 9)
            assert len(leg) == 1
            legs.add(leg[0])
            ext_triple = tuple(axis for axis in external if axis < 9)
            c[index[ext_triple], index[tuple(physical_axes)]] += value
        assert len(legs) == 1
        physical_numerator = w.T @ c @ w
        assert np.array_equal(physical_numerator, -16 * np.eye(84))
        null_legs.append(legs.pop())
    assert null_legs == [9, 10]
    first = source["basis"][0][0]
    changed = c.copy()
    changed[index[tuple(axis for axis in first[1] if axis < 9)],
            index[tuple(first[3])]] += 1
    assert not np.array_equal(w.T @ changed @ w, -16 * np.eye(84))
    report = {
        "schema": "coupled-vector-320-n0-source-physical-contraction-v1",
        "passed": True,
        "abstract_source_lines": 2,
        "null_leg_labels": null_legs,
        "physical_three_form_dimension": 84,
        "transformed_numerator_diagonal": -16,
        "transformed_numerator_offdiagonal_nonzero": 0,
        "two_three_form_denominators_product": 64,
        "physical_line_coefficient_per_null_leg": "-1/4",
        "single_coefficient_mutation_detected": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (FRAME, SOURCE, Path(bridge.__file__), Path(__file__))},
        "boundary": "The transverse tensor in each abstract scalar source line is exactly -1/4 times the diagonal 84 contraction in the pinned orthonormal physical frame. Null-leg variance and scale, physical active-Fock 84 embedding, and the coupled 2-by-2 operator remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "null_legs": null_legs, "coefficient": "-1/4"}))


if __name__ == "__main__":
    main()
