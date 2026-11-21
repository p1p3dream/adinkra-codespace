#!/usr/bin/env python3
"""Exact K_A rank and quotient size for the 13-copy affine P04 candidate."""
from __future__ import annotations

import hashlib
import itertools
import json
from fractions import Fraction
from math import comb
from pathlib import Path

import p04_aux_form_degree01_screen as form
from certify_charge_channel_basis import product
from p04_aux330_composition_screen import word
from p04_new_fermion1408_hook429_probe_v2 import C, G

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
SOURCE = BASE / "new_fermion1408_old_affine_concrete.json"
OUT = BASE / "new_fermion1408_old_affine_ka_rank.json"
DIMS = {"form0": 1, "form1": 11, "form2": 55, "form3": 165,
        "form4": 330, "form5": 462, "hook1": 65, "hook2": 429,
        "hook3": 1430, "hook4": 3003, "hook5": 4290}


def row_rank(matrix):
    if not any(any(row) for row in matrix):
        return 0
    if len(matrix) == 1:
        return 1
    return 2 if any(matrix[0][i] * matrix[1][j] !=
                    matrix[0][j] * matrix[1][i]
                    for i in range(len(matrix[0]))
                    for j in range(i + 1, len(matrix[0]))) else 1


def main():
    fit = json.loads(SOURCE.read_text())
    copy_ranks = {name: row_rank([[Fraction(x) for x in row] for row in matrix])
                  for name, matrix in fit["per_irrep"].items()}
    assert sum(copy_ranks.values()) == 13
    dimension = sum(DIMS[name] * rank for name, rank in copy_ranks.items())
    assert dimension == 6182
    selected = []
    # Each selected canonical form coordinate is exactly one C Gamma^I
    # bilinear row. The first form copy uses X0, the second X1 when rank2.
    for rank in range(6):
        name = f"form{rank}"
        if not copy_ranks[name]:
            continue
        form.RANK = rank
        form.TRIPLES = list(itertools.combinations(range(11), rank))
        kinds = ([1] if rank == 0 else
                 [0, 1] if rank in (1, 2, 3) else [0])
        for kind in kinds:
            spatial_size = rank - 1 if kind == 0 else rank
            for spatial in itertools.combinations(range(1, 11), spatial_size):
                axes = ((0,) + spatial if kind == 0 else spatial)
                j = form.TRIPLES.index(axes)
                gamma_axes = (spatial if kind == 0 else (0,) + spatial)
                expected = product(C, word(G, gamma_axes))
                factor = None
                for eps in range(32):
                    matches = [(beta, value) for row, beta, value in
                               form.source_coefficients(C, G, kind, 0, eps)
                               if row == j]
                    assert len(matches) == 1
                    beta, value = matches[0]
                    target, sign = expected[eps]
                    assert beta == target
                    scale = Fraction(value, sign)
                    if factor is None:
                        factor = scale
                    assert scale == factor
                assert factor in (-1, 1)
                selected.append({"copy": name, "X_kind": kind,
                                 "form_axes": list(axes),
                                 "Clifford_axes": list(gamma_axes),
                                 "scale": int(factor)})
    grade_counts = {str(k): sum(len(item["Clifford_axes"]) == k
                                for item in selected) for k in range(5)}
    assert grade_counts == {str(k): comb(11, k) for k in range(5)}
    assert len({tuple(item["Clifford_axes"]) for item in selected}) == 562
    # The archived complete Clifford Gram receipt proves these 562 distinct
    # signed-permutation rows are orthogonal and hence independent. All
    # active X channels belong to k<=4; no grade-5 X copy occurs here.
    gram = BASE / "new_fermion1408_gamma2_completeness.json"
    assert json.loads(gram.read_text())["all_Clifford_bilinears_grades_0_to_4"] == 562
    result = {
        "passed": True,
        "candidate_auxiliary_copies": sum(copy_ranks.values()),
        "candidate_auxiliary_dimension": dimension,
        "copy_ranks": copy_ranks,
        "canonical_form_rows_covering_Clifford_grades_zero_to_four": len(selected),
        "grade_counts": grade_counts,
        "all_562_direct_source_equals_CGamma_rows_checked_for_32_spinors": 562 * 32,
        "distinct_orthogonal_CGamma_lower_bound": 562,
        "no_active_grade_five_X_upper_bound": 562,
        "exact_joint_auxiliary_gauge_rank_at_e0": 562,
        "exact_auxiliary_quotient_dimension_at_e0": dimension - 562,
        "old_fermion_quotient_dimension": 320,
        "A_to_A_new_fermion_rank_gap_if_no_more_gauge_or_constraints": dimension - 562 - 320,
        "selected_rows_digest": hashlib.sha256(json.dumps(selected, sort_keys=True).encode()).hexdigest(),
        "scope": "Exact p=e0 rank of K_A for the displayed 13-copy canonical X factorization, using 562 direct C Gamma rows and the complete grade0-4 Gram plus a no-grade5 upper bound. No full A-A closure, alternate gauge graph, or physical quotient claim.",
        "input_sha256": {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
                         for path in (SOURCE, gram)},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(dimension, 562, dimension - 562, dimension - 562 - 320)


if __name__ == "__main__":
    main()
