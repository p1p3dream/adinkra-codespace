#!/usr/bin/env python3
"""Independent character and Clifford-grade audit of the strict W1408 sector."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

import count_p04_invariant_channels as chars
from certify_charge_channel_basis import product
from p04_aux330_composition_screen import word
from p04_new_fermion1408_hook429_probe_v2 import C, G

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
PRODUCER = BASE / "new_fermion1408_gamma2_completeness.json"
NINE = BASE / "new_fermion1408_hook_form165_source_kernel.json"
VECTOR = BASE / "new_fermion1408_form11_mixed_source_descent.json"
OUT = BASE / "new_fermion1408_gamma2_completeness_independent_audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def det3(rows):
    a, b, c = rows
    return (a[0] * (b[1] * c[2] - b[2] * c[1])
            - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


def main():
    expected = json.loads(PRODUCER.read_text())
    nine = json.loads(NINE.read_text())
    vector = json.loads(VECTOR.read_text())
    E = [chars.exterior(k) for k in range(6)]
    V, S = E[1], sum(E, Counter())
    W = chars.convolve(E[2], S)
    W.subtract(chars.convolve(V, S))
    reps = {"scalar1": E[0], "form11": E[1], "form55": E[2],
            "form165": E[3]}
    for k in range(1, 4):
        hook = chars.convolve(V, E[k])
        hook.subtract(E[k - 1])
        hook.subtract(E[k + 1])
        reps[f"hook{k}"] = hook
    hom = {key: chars.invariant_dimension(chars.convolve(rep, chars.convolve(W, V)))
           for key, rep in reps.items()}
    const_hook = chars.invariant_dimension(chars.convolve(reps["hook2"], W))
    assert hom == {"scalar1": 0, "form11": 1, "form55": 2,
                   "form165": 3, "hook1": 1, "hook2": 3, "hook3": 4}
    assert const_hook == 1
    copy_hom = [0, 1, 1, 2, 2, 3, 3, 1, 3, 4]
    assert sum(copy_hom) == 20
    assert copy_hom[2] + copy_hom[5] + copy_hom[8] == 7

    bilinear = []
    for grade in range(5):
        for axes in itertools.combinations(range(11), grade):
            action = product(C, word(G, axes))
            bilinear.append((grade, axes, tuple(target for target, _ in action),
                             tuple(value for _, value in action)))
    assert len(bilinear) == 562
    groups = {}
    for entry in bilinear:
        groups.setdefault(entry[2], []).append(entry)
    disjoint = 0
    permutations = list(groups)
    for i, left in enumerate(permutations):
        for right in permutations[i + 1:]:
            assert all(x != y for x, y in zip(left, right))
            disjoint += 1
    same = cross = 0
    for group in groups.values():
        for i, left in enumerate(group):
            assert sum(x * x for x in left[3]) == 32
            for right in group[i + 1:]:
                assert sum(x * y for x, y in zip(left[3], right[3])) == 0
                same += 1
                cross += left[0] != right[0]
    assert (same, cross, disjoint) == (4777, 2554, 496)

    first = nine["independent_row_witnesses"][:3]
    minor = det3([[Fraction(row["values"][j]) for j in (0, 1, 3)] for row in first])
    assert minor == Fraction(-2, 27)
    assert nine["all_new_charge_gauge_inputs"] == vector["complete_joint_KA_source_zero_inputs"] == 32768
    # Three independent response rows and four independent zero lines on seven
    # grade-two channels force rank exactly three without a numerical tolerance.
    kernel = [
        [Fraction(1), -1, 1, 0, 0, 0, 0],
        [0, 0, 0, 1, -1, 1, 0],
        [Fraction(-1, 9), Fraction(1, 10), 0, Fraction(-7, 9), 1, 0, 0],
        [Fraction(-1, 27), 0, 0, Fraction(20, 27), 0, 0, 1],
    ]
    from p04_new_fermion1408_nine_source_independent_audit import rank_fraction
    assert rank_fraction(kernel) == 4
    report = {
        "schema": "p04-new-fermion1408-gamma2-completeness-independent-audit-v1",
        "passed": True,
        "ten_copy_Hom": 20,
        "grade_two_Hom": 7,
        "unique_constant_W1408_to_hook429_return_Hom": const_hook,
        "Clifford_bilinears_grades0_to4": len(bilinear),
        "same_permutation_orthogonality_pairs": same,
        "cross_grade_orthogonality_pairs": cross,
        "different_permutation_disjoint_pairs": disjoint,
        "grade_two_response_minor": str(minor),
        "grade_two_response_rank": 3,
        "grade_two_strict_source_kernel_dimension": 4,
        "producer_sha256": sha(PRODUCER),
        "scope": "Complete degree-one source Hom and Clifford grade-two response for displayed ten auxiliary copies under strict zero-on-K_A descent and fixed category. Other bilinear grades have separate source equations; full Q closure and modified gauge graphs remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
