#!/usr/bin/env python3
"""Independent bounded audit of the form-55 holdout and K_A dimension count."""

from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from math import comb
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(name: str) -> dict:
    return json.loads((BASE / name).read_text())


def rank_at_most_two(matrix: list[list[Fraction]]) -> int:
    if not any(any(row) for row in matrix):
        return 0
    if len(matrix) == 1:
        return 1
    a, b = matrix
    if not any(a) or not any(b):
        return 1
    first = next(i for i, value in enumerate(a) if value)
    return 1 if all(a[first]*b[i] == b[first]*a[i] for i in range(len(a))) else 2


def main() -> None:
    fit = load("new_fermion1408_old_affine_two_block.json")
    hold = load("new_fermion1408_old_affine_two_block_form55_holdout.json")
    ka = load("new_fermion1408_old_affine_ka_rank.json")
    assert fit["passed"] and hold["passed"] and ka["passed"]
    assert hold["input_sha256"][str((BASE / "new_fermion1408_old_affine_two_block.json").relative_to(ROOT))] == sha(BASE / "new_fermion1408_old_affine_two_block.json")

    # A direct fixed-pair gamma-word calculation in the producer establishes
    # the six order responses. Recontract the saved order vector independently.
    response = [Fraction(v) for v in hold["six_return_order_diagonal_functional"]]
    assert response == [2, -2, 2, -2, 2, 2]
    coefficients = [Fraction(v) for v in fit["per_irrep"]["form2"][0]]
    assert len(coefficients) == 6
    diagonal = sum(x*y for x, y in zip(coefficients, response))
    assert diagonal == Fraction(-10283,648)
    assert all(Fraction(v) == diagonal for v in hold["all_45_spatial_diagonal_entries"].values())
    assert len(hold["all_45_spatial_diagonal_entries"]) == comb(10,2)
    assert diagonal - 1 == Fraction(-10931,648) == Fraction(hold["ungauged_residual"])
    assert hold["all_32_form55_X0_gauge_sources_have_a_time_index"]

    # Recompute displayed auxiliary copy multiplicities and dimension without
    # importing the primary rank producer.
    dims = {"form0":1,"form1":11,"form2":55,"form3":165,"form4":330,"form5":462,
            "hook1":65,"hook2":429,"hook3":1430,"hook4":3003,"hook5":4290}
    matrix = {name: [[Fraction(v) for v in row] for row in rows]
              for name, rows in fit["per_irrep"].items()}
    ranks = {name: rank_at_most_two(rows) for name, rows in matrix.items()}
    assert ranks == ka["copy_ranks"] and sum(ranks.values()) == 13
    aux_dim = sum(dims[name]*r for name,r in ranks.items())
    assert aux_dim == 6182 == ka["candidate_auxiliary_dimension"]
    assert ka["grade_counts"] == {str(k): comb(11,k) for k in range(5)}
    assert sum(comb(11,k) for k in range(5)) == 562
    assert ka["exact_joint_auxiliary_gauge_rank_at_e0"] == 562
    assert aux_dim - 562 == 5620 == ka["exact_auxiliary_quotient_dimension_at_e0"]
    assert 5620 - 320 == 5300 == ka["A_to_A_new_fermion_rank_gap_if_no_more_gauge_or_constraints"]

    receipt = {
        "schema": "p04-w1408-old-affine-form55-independent-audit-v1",
        "passed": True,
        "input_sha256": {name: sha(BASE / name) for name in (
            "new_fermion1408_old_affine_two_block.json",
            "new_fermion1408_old_affine_two_block_form55_holdout.json",
            "new_fermion1408_old_affine_ka_rank.json")},
        "form55_spatial_diagonal": str(diagonal),
        "form55_ungauged_residual": str(diagonal-1),
        "spatial_pairs_checked_in_primary": 45,
        "active_auxiliary_copies": 13,
        "auxiliary_dimension": aux_dim,
        "joint_K_A_rank_primary": 562,
        "quotient_dimension": 5620,
        "rank_gap_if_no_more_gauge_or_constraints": 5300,
        "scope": "The concrete two-block 13-copy affine fit fails the fixed-pair form55-X0 spatial diagonal, which is untouched by its displayed reference gauge. Exact K_A rank562 is hash-bound to primary Clifford Gram and source-row audit; this receipt independently checks copy ranks, grade counts and arithmetic, not every 17,984 source row. Other affine fits and gauge presentations remain open.",
    }
    out = BASE / "new_fermion1408_old_affine_form55_independent_audit.json"
    out.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(out,sha(out))


if __name__ == "__main__":
    main()
