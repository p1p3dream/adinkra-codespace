#!/usr/bin/env python3
"""Bind the finite, exact special-fibre scalar kernel section and its limits."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
KERNEL = BASE / "coupled_vector_320_fk_n0_degree2_scalar_kernel_basis_v1.json"
FIRST = BASE / "coupled_vector_320_fk_degree2_84_first_lift_by_highest_v1.json"
SECOND = BASE / "coupled_vector_320_fk_degree2_84_survivor_second_lift_by_highest_v1.json"
TAIL = BASE / "coupled_vector_320_fk_degree2_84_survivor_zero_tail_v1.json"
GRADE3 = BASE / "coupled_vector_320_fk_degree2_84_scalar_first_correction_basis_v1.json"
GRADE4 = BASE / "coupled_vector_320_fk_degree2_84_survivor_grade4_scalar_basis_v1.json"
AFFINE = BASE / "coupled_vector_320_fk_degree2_84_second_lift_affine_class_v1.json"
CHARGE = BASE / "coupled_vector_320_fk_radical_charge_split_v1.json"
OUT = BASE / "coupled_vector_320_fk_finite_null_scalar_section_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    receipts = {name: json.loads(path.read_text()) for name, path in (
        ("kernel", KERNEL), ("first", FIRST), ("second", SECOND),
        ("tail", TAIL), ("grade3", GRADE3), ("grade4", GRADE4),
        ("affine", AFFINE), ("charge", CHARGE))}
    assert all(receipt["passed"] for receipt in receipts.values())
    assert [x["weight_doubled"] for x in receipts["kernel"]["blocks"]] == [
        [2, 2, 0, 0], [2, 2, 2, 0], [2, 2, 2, 0]]
    assert receipts["affine"]["surviving_leader_combination"] == [4, -21]
    first = receipts["first"]["cases"]
    assert [x["leading_case"] for x in first] == ["kernel_84_a", "kernel_84_b"]
    assert [[c["degree3_source_coefficient"] for c in x["channels"]]
            for x in first] == [["i/2688", "i/5376"],
                               ["i/5376", "i/5376"]]
    assert [x.get("source_coefficient") for x in receipts["second"]["channels"]] == [
        "11/737280", "-11/344064", None, "11/245760", "11/1032192"]
    assert receipts["tail"]["highest_projection_nonzero_tensor_cells_by_type"] == [0] * 5
    assert receipts["tail"]["grade4_scalar_source_coefficients_numerator"] == [
        77, -165, 231, 55]
    assert receipts["tail"]["grade4_scalar_source_coefficients_denominator"] == 5160960
    assert [Fraction(77, 5160960), Fraction(-165, 5160960),
            Fraction(231, 5160960), Fraction(55, 5160960)] == [
        Fraction(11, 737280), Fraction(-11, 344064),
        Fraction(11, 245760), Fraction(11, 1032192)]
    assert [x["scalar_support"] for x in receipts["grade3"]["cases"][0]["blocks"]] == [
        102272, 111264]
    assert [x["scalar_support"] for x in receipts["grade3"]["cases"][1]["blocks"]] == [
        101504, 110880]
    assert [x["scalar_support"] for x in receipts["grade4"]["blocks"]] == [
        52448, 30960, 65408, 65448]
    report = {
        "schema": "coupled-vector-320-fk-finite-null-scalar-section-v1",
        "passed": True,
        "nonzero_special_fibre_scalar_kernel_section": True,
        "source_radical_degrees": [2, 3, 4],
        "degree2_source": "4*K84a - 21*K84b",
        "degree3_source": "(i/5376)*(4*(2*G_a128 + G_a432) - 21*(G_b128 + G_b432))",
        "degree4_source": "(77*H_2222 - 165*H_4000 + 231*H_4222 + 55*H_4400)/5160960",
        "lower_and_upper_source_degrees_zero": True,
        "degree2_diagonal_constraint_zero": True,
        "degree3_coupled_constraint_zero_by_complete_highest_contractions": True,
        "degree4_coupled_constraint_zero_by_complete_highest_contractions": True,
        "degree5_radical_tail_zero_by_complete_highest_contractions": True,
        "degree5_tail_mutation_detected": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (KERNEL, FIRST, SECOND, TAIL, GRADE3, GRADE4,
                          AFFINE, CHARGE, Path(__file__))},
        "boundary": "Positive, nonzero finite scalar kernel section of the fixed coupled constraint at the generic null special fibre only. The section may fail to lift over the regular momentum DVR or have zero physical Fhat readout. Incoming odd16, gauge quotient, Lorentz null rotations, off-shell closure, and irreducibility are not established.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT), "source_degrees": [2, 3, 4]}))


if __name__ == "__main__":
    main()
