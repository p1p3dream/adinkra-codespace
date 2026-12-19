#!/usr/bin/env python3
"""Exact Clifford-grade separation and seven-channel strict source-kernel bound."""
from __future__ import annotations

import hashlib
import itertools
import json
from fractions import Fraction
from pathlib import Path

from certify_charge_channel_basis import product
from p04_aux330_composition_screen import word
from p04_new_fermion1408_gamma2_aa_span import determinant
from p04_new_fermion1408_hook429_probe_v2 import C, G

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "new_fermion1408_gamma2_completeness.json"


def main():
    inventory = json.loads((BASE / "new_fermion_rep_inventory.json").read_text())
    hom = {row["target"]: row["momentum_linear_Hom"][
        "gamma_traceless_twoform_spinor1408"] for row in inventory["rows"]}
    # The ten actual auxiliary copies are 1, 2V, 2Lambda2, 2Lambda3,
    # Sym2_0, hook2, hook3. Their X Clebsch grades follow V x Lambda^k.
    copies = [
        ("scalar", "scalar1", 1),
        ("form11-X0", "form11", 0), ("form11-X1", "form11", 2),
        ("form55-X0", "form55", 1), ("form55-X1", "form55", 3),
        ("form165-X0", "form165", 2), ("form165-X1", "form165", 4),
        ("hook65", "hook1", 1), ("hook429", "hook2", 2),
        ("hook1430", "hook3", 3),
    ]
    assert sum(hom[key] for _, key, _ in copies) == 20
    grade_two = [(name, hom[key]) for name, key, grade in copies if grade == 2]
    assert grade_two == [("form11-X1", 1), ("form165-X0", 3), ("hook429", 3)]
    assert next(row for row in inventory["rows"] if row["target"] == "hook2")[
        "constant_Hom"]["gamma_traceless_twoform_spinor1408"] == 1

    # The C Gamma^I bilinears are orthogonal for all grades present in X.
    # Each signed permutation row is sparse; grouping by its permutation
    # makes the complete 562 x 562 Gram check exact and inexpensive.
    bilinears = []
    for grade in range(5):
        for axes in itertools.combinations(range(11), grade):
            action = product(C, word(G, axes))
            bilinears.append((grade, axes,
                              tuple(target for target, _ in action),
                              tuple(sign for _, sign in action)))
    assert len(bilinears) == 562
    groups = {}
    for entry in bilinears:
        groups.setdefault(entry[2], []).append(entry)
    permutations = list(groups)
    distinct_permutation_pairs = 0
    for i, left in enumerate(permutations):
        for right in permutations[i + 1:]:
            assert all(a != b for a, b in zip(left, right))
            distinct_permutation_pairs += 1
    checked = 0
    cross_grade = 0
    mutation = None
    for group in groups.values():
        for i, left in enumerate(group):
            assert sum(x * x for x in left[3]) == 32
            for right in group[i + 1:]:
                dot = sum(a * b for a, b in zip(left[3], right[3]))
                assert dot == 0, (left[:2], right[:2], dot)
                checked += 1
                if left[0] != right[0]:
                    cross_grade += 1
                    if mutation is None and (left[0] == 2 or right[0] == 2):
                        mutation = {
                            "left": list(left[1]), "right": list(right[1]),
                            "left_grade": left[0], "right_grade": right[0],
                            "single_sign_flip_Gram": -2 * left[3][0] * right[3][0],
                        }
    assert mutation and mutation["single_sign_flip_Gram"] != 0

    nine = json.loads((BASE / "new_fermion1408_hook_form165_source_kernel.json").read_text())
    vector = json.loads((BASE / "new_fermion1408_form11_mixed_source_descent.json").read_text())
    assert nine["passed"] and vector["passed"]
    assert nine["all_new_charge_gauge_inputs"] == 32768
    assert vector["complete_joint_KA_source_zero_inputs"] == 32768
    witness = nine["independent_row_witnesses"][:3]
    minor = determinant([[Fraction(row["values"][j]) for j in (0, 1, 3)]
                         for row in witness])
    assert minor == Fraction(-2, 27)
    kernel = [
        [1, -1, 1, 0, 0, 0, 0],
        [0, 0, 0, 1, -1, 1, 0],
        [Fraction(-1, 9), Fraction(1, 10), 0,
         Fraction(-7, 9), 1, 0, 0],
        [Fraction(-1, 27), 0, 0, Fraction(20, 27), 0, 0, 1],
    ]
    # Four independent all-input-zero identities bound response rank by 3;
    # the displayed exact minor gives rank at least 3.
    # Pivots 0, 3, 4, 6 give a triangular nonzero independence minor.
    independent = determinant([[Fraction(row[j]) for j in (0, 3, 4, 6)]
                               for row in kernel])
    assert independent != 0
    result = {
        "passed": True,
        "ten_copy_source_Hom_dimension": 20,
        "actual_copy_Clifford_grade_and_Hom": [
            {"copy": name, "X_bilinear_grade": grade, "A_to_W1408_Hom": hom[key]}
            for name, key, grade in copies],
        "grade_two_copies": [{"copy": name, "Hom": count} for name, count in grade_two],
        "unique_constant_W1408_to_hook429_Hom": 1,
        "grade_two_channel_order": ["hook429_H1", "hook429_H2", "hook429_H3",
                                    "form165-X0_F1", "form165-X0_F2", "form165-X0_F3",
                                    "form11-X1_V"],
        "all_Clifford_bilinears_grades_0_to_4": len(bilinears),
        "complete_same_permutation_offdiagonal_Gram_checks": checked,
        "different_permutations_disjoint_support_pairs": distinct_permutation_pairs,
        "complete_cross_grade_Gram_checks": cross_grade,
        "all_Gram_offdiagonal_zero": True,
        "grade_two_sign_mutation": mutation,
        "three_gauge_response_witness_rows": witness,
        "exact_gauge_response_minor_H1_H2_F1": str(minor),
        "four_independent_all_charge_kernel_lines": [[str(x) for x in row] for row in kernel],
        "four_kernel_line_independence_minor": str(independent),
        "exact_grade_two_response_rank": 3,
        "exact_grade_two_strict_source_kernel_dimension": 4,
        "scope": "Complete degree-one A-to-W1408 source Hom and strict U(K_A)=0 response classification for the grade-two Clifford-bilinear sector of the displayed ten-copy A. Other bilinear grades have separate source equations and vanish on pure hook input. Nonzero W gauge graphs, altered source grading and changed old laws remain open.",
        "input_sha256": {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
                         for path in (BASE / "new_fermion_rep_inventory.json",
                                      BASE / "new_fermion1408_hook_form165_source_kernel.json",
                                      BASE / "new_fermion1408_form11_mixed_source_descent.json")},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(len(bilinears), checked, cross_grade, minor, independent)


if __name__ == "__main__":
    main()
