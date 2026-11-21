#!/usr/bin/env python3
"""Exact degree-three highest-factor preimages for both degree-two 84 leaders."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PROJ = BASE / "coupled_vector_320_fk_n0_third_lift_affine_obstruction_v1.json"
FACTOR = BASE / "coupled_vector_320_fk_degree3_factor_block_v1.json"
OUT = BASE / "coupled_vector_320_fk_degree2_84_preimage_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    cases = json.loads(PROJ.read_text())["cases"][2:]
    blocks = json.loads(FACTOR.read_text())["blocks"]
    chosen = [
        [[17, 0, 0, -7, -17, 0, 0, 17, 63, 0, 0],
         [16, 0, 0, 37, 0, 0, -26, 630]],
        [[7, 0, 0, 1, -7, 0, 0, 7, 24, 0, 0],
         [1, 0, 0, 3, 0, 0, -3, 60]],
    ]
    scales = [[192, 384], [384, 192]]
    result = []
    for case, numerator, denominator in zip(cases, chosen, scales):
        assert case["highest_coordinate_denominator"] == 1
        channels = []
        for factor, target, source, scale in zip(
                blocks, case["highest_projection_coordinates"],
                numerator, denominator):
            matrix = [[imag for real, imag in row]
                      for row in factor["coefficient_numerators"]]
            assert all(real == 0 for row in factor["coefficient_numerators"]
                       for real, _ in row)
            assert all(sum(a * x for a, x in zip(row, source)) ==
                       scale * factor["coefficient_denominator"] * y
                       for row, y in zip(matrix, target))
            channels.append({
                "weight_doubled": factor["weight_doubled"],
                "source_highest_numerator": source,
                "source_highest_denominator": scale,
                "source_complex_factor_for_negative_residual": "i",
                "target_highest_coordinates": target,
            })
        result.append({"leading_case": case["name"], "channels": channels})
    report = {
        "schema": "coupled-vector-320-fk-degree2-84-preimage-v1",
        "passed": True,
        "cases": result,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (PROJ, FACTOR, Path(__file__))},
        "boundary": "Exact highest-factor image solutions for both surviving degree-two 84 leaders. They fix degree-three source highest combinations but do not themselves build complete invariant scalar vectors or check a full first-lift equation.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT)}))


if __name__ == "__main__":
    main()
