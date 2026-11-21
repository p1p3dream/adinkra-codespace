#!/usr/bin/env python3
"""Replay the saved scalar-14 Fhat image with the exact DVR lattice core."""

from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from dvr_jet_lattice import Jet, image_lattice, multiply, zero

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "results/constrained_construction_scalar14_image_generator_v1/normal.json"
SOURCE_SHA = "023d7fe36314d8dbb2c588bd3f9916acf4c39f3e6460a7ea5022e4bbf8b31ef8"
OUT = ROOT / "results/direct_splitting_grade14_scalar_fhat_dvr_20261031/receipt.json"
PRECISION = 9


def main() -> None:
    data = SOURCE.read_bytes()
    if hashlib.sha256(data).hexdigest() != SOURCE_SHA:
        raise AssertionError("saved scalar-14 image input drift")
    source = json.loads(data)
    if not source["passed"] or source["valuation"] != 3 or source["constant_c"] != 115075344384000:
        raise AssertionError("saved scalar-14 contract drift")
    z = zero(PRECISION)
    matrix = [[z for _ in range(14)] for _ in range(14)]
    projected: dict[int, tuple[list[Fraction], list[Fraction]]] = {}
    for item in source["degree_projections"]:
        degree = item["degree"]
        projected[degree] = (
            [Fraction(x, item["u_den"]) for x in item["u_num"]],
            [Fraction(x, item["v_den"]) for x in item["v_num"]],
        )
    if sorted(projected) != [3, 5, 7, 9, 11, 13]:
        raise AssertionError("radical degree blocks drift")
    for k, (u, _) in projected.items():
        for l, (_, v) in projected.items():
            exponent = 8 + (l - k) // 2
            if exponent >= PRECISION:
                continue
            for row in range(14):
                for col in range(14):
                    if u[row] and v[col]:
                        matrix[row][col] = matrix[row][col] + Jet.make(
                            [0] * exponent + [u[row] * v[col] / 16], PRECISION)
    b = [Jet.make((Fraction(x, source["preimage_den"]),), PRECISION)
         for x in source["preimage_num"]]
    actual = [row[0] for row in multiply(matrix, [[x] for x in b])]
    expected = [z for _ in range(14)]
    for k, (u, _) in projected.items():
        exponent = 3 + (13 - k) // 2
        for row in range(14):
            expected[row] = expected[row] + Jet.make([0] * exponent + [u[row]], PRECISION)
    if actual != expected:
        raise AssertionError("saved scalar preimage fails exact jet replay")
    square = multiply(matrix, matrix)
    if any(x.valuation != PRECISION for row in square for x in row):
        raise AssertionError("Ftilde^2 != s^8 Ftilde through jet8")
    lattice = image_lattice(matrix)
    if lattice.valuations_below_precision != (3,) or lattice.pointwise_image_rank:
        raise AssertionError("scalar-14 intrinsic valuation mismatch")
    receipt = {
        "passed": True,
        "source_sha256": SOURCE_SHA,
        "precision": PRECISION,
        "visible_intrinsic_rank": lattice.visible_rank,
        "pointwise_image_rank": lattice.pointwise_image_rank,
        "visible_invariant_valuations": list(lattice.valuations_below_precision),
        "preimage_identity_exact_through": PRECISION - 1,
        "projector_square_identity_exact_through": PRECISION - 1,
        "scope": "Saved original scalar-14 Fhat image only. Not the degree-14 vector constrained image or its low-type map.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(receipt, sort_keys=True, indent=2) + "\n")
    print(json.dumps(receipt, sort_keys=True))


if __name__ == "__main__":
    main()
