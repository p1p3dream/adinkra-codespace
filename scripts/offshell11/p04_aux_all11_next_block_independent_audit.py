#!/usr/bin/env python3
"""Independent scalar-gauge image and next-block rank preflight."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

import p04_aux_mixed_y_gauge_independent_audit as dense
from p04_aux_all11_gauge_linear_independent_audit import insert

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
SOLUTION = BASE / "all11_gauge_solution.json"
FULL = BASE / "all11_gauge_full_e0.json"
OLD_GAUGE = BASE / "gauge_image_independent_audit.json"
TARGET = BASE / "next_block_rank.json"
OUT = BASE / "next_block_independent_audit.json"

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def rank(matrix):
    basis = {}
    for row in matrix:
        insert(row, basis)
    return len(basis)

def main():
    solution = json.loads(SOLUTION.read_text())
    full = json.loads(FULL.read_text())
    old = json.loads(OLD_GAUGE.read_text())
    target = json.loads(TARGET.read_text())
    assert solution["passed"] and full["passed"] and old["passed"] and target["passed"]
    matrices = {entry["irrep"]: [[Fraction(v) for v in row]
                for row in entry["coefficient_matrix"]] for entry in solution["per_irrep"]}
    for name in ("form1", "form2", "form3"):
        assert rank(matrices[name]) == 2
    for name in ("hook1", "hook2", "hook3", "form0"):
        assert rank(matrices[name]) == 1
    for name in ("form4", "form5", "hook4", "hook5"):
        assert rank(matrices[name]) == 0
    # At gauge input psi_0=epsilon, the new scalar X1 row is C Gamma_0.
    # The existing hook65 pair(0,0) row is -20 C Gamma_0, so the new
    # scalar output cannot increase the 352-dimensional image rank.
    scalar = dense.C @ dense.G[0]
    hook_pair00 = np.column_stack([dense.h1_x(0, 0, eps) for eps in range(32)])
    assert np.array_equal(hook_pair00, -20 * scalar)
    assert np.count_nonzero(scalar) == 32
    assert all(int(hook_pair00[beta, eps]) == -20 * int(scalar[beta, eps])
               for beta in range(32) for eps in range(32))
    # Invertible form copy changes and nonzero hook copies preserve the
    # canonical nine-copy X image. The scalar row is already in it.
    gauge_rank = old["exact_image_rank"]
    assert gauge_rank == 352
    total = solution["total_bosonic_dimension_for_this_solution"]
    assert total == 2387
    aux_quotient = total - gauge_rank
    old_fermion_quotient = 320
    old_boson_quotient = 175
    assert aux_quotient == 2035
    assert aux_quotient - old_fermion_quotient == 1715
    assert old_boson_quotient + aux_quotient - old_fermion_quotient == 1890
    assert 32768 - (old_boson_quotient + aux_quotient) == 30558
    assert 32768 - old_fermion_quotient == 32448
    assert target["new_boson_minimal_gauge_quotient"] == aux_quotient
    assert target["A_to_A_rank_deficiency_without_new_fermions"] == 1715
    assert target["minimum_new_fermion_classes_from_total_parity"] == 1890
    result = {
        "schema": "p04-aux-all11-next-block-independent-audit-v1",
        "passed": True,
        "scalar_hook65_row_relation": "X_form0,1=C Gamma_0=-(1/20) X_hook65,pair00 on psi_0",
        "scalar_relation_exact_entries": 1024,
        "new_solution_form_copy_ranks": [2, 2, 2],
        "new_solution_hook_copy_ranks": [1, 1, 1],
        "minimal_auxiliary_gauge_rank": gauge_rank,
        "auxiliary_gauge_quotient_dimension": aux_quotient,
        "XY_rank_upper_bound_on_quotient": old_fermion_quotient,
        "auxiliary_translation_rank_deficiency": 1715,
        "boson_fermion_parity_gap": 1890,
        "strict_full32_additional_boson_classes": 30558,
        "strict_full32_additional_fermion_classes": 32448,
        "scope": "Necessary generic-nonnull size bounds for the displayed ten-copy factorization with exactly minimal K_A and fixed old psi quotient. Added gauge, constraints, new fermions, or changed quotient alter the numbers.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (SOLUTION, FULL, OLD_GAUGE, TARGET)}}
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT))

if __name__ == "__main__":
    main()
