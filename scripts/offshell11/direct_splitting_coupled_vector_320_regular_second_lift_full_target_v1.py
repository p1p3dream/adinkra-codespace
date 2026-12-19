#!/usr/bin/env python3
"""Bind the invariant coordinate solve to full projected second-order closure."""

from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
FILES = {
    "low": BASE / "null320_lowtype.json",
    "first": BASE / "coupled_vector_320_regular_first_lift_polynomial_v1.json",
    "defect": BASE / "coupled_vector_320_regular_second_defect_lowtype_v1.json",
    "solution": BASE / "coupled_vector_320_regular_second_lift_exact_v1.json",
    "matrix": BASE / "coupled_vector_320_theta6_target_matrix_v1.json",
    "frame": BASE / "coupled_vector_320_theta5_target_pivots_v1.json",
    "character": BASE / "coupled_vector_320_theta5_target_character_v1.json",
    "source": BASE / "theta6_lowering.json",
    "source_labels": BASE / "theta6_image.json",
}
OUT = BASE / "coupled_vector_320_regular_second_lift_full_target_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    data = {name: json.loads(path.read_text()) for name, path in FILES.items()}
    assert all(value["passed"] for value in data.values())
    assert data["character"]["invariant_target_dimension"] == 88
    assert data["frame"]["invariant_target_coordinate_rows"] == 88
    assert len(data["frame"]["paired_physical_rows"]) == 88
    assert data["solution"]["exact_image_rank"] == 87
    assert data["solution"]["full_invariant_target_exact_checks"] == 264
    assert data["defect"]["s_zero_raw_cell_matches_negative_archived_full_defect"]
    assert data["low"]["kernel_L330_values"][0] == [2112, 0]
    assert data["solution"]["source_scale"] == 5760
    columns = data["matrix"]["matrix_columns"]
    target = data["defect"]["rows_gaussian_integer_scale_5760"]
    solutions = data["solution"]["correction_coefficients_by_s_power"]
    assert len(columns) == 119 and len(target) == 88 and len(solutions) == 3
    assert data["source"]["physical_scalar_channel_count"] == 105
    assert data["source_labels"]["source_channel_labels"][:105]
    old_only = True
    real_only = True
    checks = 0
    for power, entries in enumerate(solutions):
        for index, *_ in entries:
            old_only &= index < 105
        for _, _, _, imaginary, _ in entries:
            real_only &= imaginary == 0
        for row in range(88):
            re = Fraction(target[row][power][0])
            im = Fraction(target[row][power][1])
            for index, rnum, rden, inum, iden in entries:
                ar, ai = columns[index][row]
                x, y = Fraction(rnum, rden), Fraction(inum, iden)
                re += ar * x - ai * y
                im += ar * y + ai * x
            assert re == im == 0
            checks += 1
    assert checks == 264 and old_only and real_only
    result = {
        "schema": "coupled-vector-320-regular-second-lift-full-target-v1",
        "passed": True,
        "formal_momentum": "p=t(v1+s*w1)",
        "source_polynomial": "U2+t U4(s)+t^2 U6(s)",
        "U4_transverse_degree": 1,
        "U6_transverse_degree": 2,
        "projected_equation_zero_through_momentum_order": 2,
        "full_target_reason": "The source coefficients, both null momenta, and the projected operator are Spin9-equivariant. Their theta-five defect lies in the 88-dimensional invariant target. The saved 88-row physical frame is injective on that invariant target. Exact zero at all 88 rows for each s coefficient therefore means zero at every projected target coordinate.",
        "invariant_target_dimension": 88,
        "invariant_coordinate_checks": checks,
        "theta6_solution_nonzero_channels_by_s_power": [len(x) for x in solutions],
        "theta6_solution_uses_only_fourform_channels": old_only,
        "theta6_solution_coefficients_real_rational": real_only,
        "fixed_scalar_constant_L330": 2112,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in FILES.values()},
        "boundary": "Full projected equation through order two for one scalar-led invariant formal source. It is not a complete 15-order source, an intrinsic Fhat image, gauge complex, off-shell closure or irreducibility theorem.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT), "checks": checks,
                      "old_only": old_only}))


if __name__ == "__main__":
    main()
