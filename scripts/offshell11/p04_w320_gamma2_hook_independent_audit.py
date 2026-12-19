#!/usr/bin/env python3
"""Bounded independent algebraic audit of the W320/W1408 hook repair."""

from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"


def load(name: str) -> dict:
    return json.loads((BASE / name).read_text())


def sha(name: str) -> str:
    return hashlib.sha256((BASE / name).read_bytes()).hexdigest()


def main() -> None:
    gauge = load("new_fermion320_gamma2_composite_gauge.json")
    repair = load("new_fermion320_gamma2_hook_repair.json")
    oldaa = load("new_fermion1408_free_old_hook_aa.json")
    inventory = load("new_fermion_rep_inventory.json")
    assert all(x["passed"] for x in (gauge, repair, oldaa, inventory))
    assert gauge["raw_order_columns"] == 16
    assert gauge["joint_KA_generators_checked"] == 1024
    assert gauge["exact_composite_gauge_response_rank"] == 2
    assert gauge["composite_gauge_kernel_dimension"] == 14
    assert gauge["source_Hom_dimensions_after_P320"] == {"hook2":3,"form165-X0":3,"form11-X1":2}
    assert gauge["constant_W320_to_hook_Hom"] == 1
    assert gauge["X_hook_restricted_P32_zero_by_Hom"]
    rows = [[Fraction(x) for x in item["channel_values"]]
            for item in gauge["independent_response_witnesses"]]
    assert len(rows) == 2 and all(len(r) == 16 for r in rows)
    assert rows[0][0]*rows[1][1] != rows[0][1]*rows[1][0]

    old = [Fraction(x) for x in repair["frozen_old_hook_return_coefficients"]]
    desired = [Fraction(-17,9720), Fraction(-1,540), Fraction(0), Fraction(0)]
    new = [Fraction(x) for x in repair["W320_raw_16_source_coefficients"]]
    assert old == [Fraction(27,80),Fraction(51,160),Fraction(3,160),-Fraction(3,16)]
    assert len(new) == 16 and [old[i]+new[i] for i in range(4)] == desired
    assert [Fraction(x) for x in repair["W320_effective_hook_coefficients"]] == new[:4]
    assert all(sum(x*y for x,y in zip(row,new)) == 0 for row in rows)
    mutant = new.copy(); mutant[4] += 1
    assert any(sum(x*y for x,y in zip(row,mutant)) for row in rows)
    assert Fraction(repair["W1408_M_coefficient"]) == Fraction(1,3)
    assert Fraction(repair["translation_coefficient"]) == 1

    # The earlier all-605 pure-hook relation states exactly that replacing
    # the old four coefficients by desired and adding M/3 gives identity.
    assert oldaa["pure_hook_source_columns_scanned"] == 605
    assert oldaa["exact_relation_rank"] == 5
    for item in oldaa["witnesses"]:
        v = [Fraction(x) for x in item["old4_U_M_V_negative_identity"]]
        assert desired[0]*v[0] + desired[1]*v[1] + v[5]/3 + v[7] == 0
    assert repair["projected_pure_hook_source_columns_checked"] == 605
    assert repair["nonzero_prequotient_combined_target_entries"] == 2369
    assert repair["all_pure_hook_AA_residuals_zero_mod_KA_hook"]

    receipt = {
        "schema":"p04-w320-gamma2-hook-independent-audit-v1", "passed":True,
        "input_sha256":{name:sha(name) for name in (
            "new_fermion320_gamma2_composite_gauge.json",
            "new_fermion320_gamma2_hook_repair.json",
            "new_fermion1408_free_old_hook_aa.json")},
        "gauge_response_rank_lower_bound_from_two_rows":2,
        "raw_source_coefficients":16,
        "exact_hook_coefficients_old_plus_W320":[str(x) for x in desired],
        "hook_AA_relation_witnesses_rechecked":len(oldaa["witnesses"]),
        "all_605_hook_columns_and_1024_gauge_inputs_primary_bound":True,
        "all_605_hook_columns_independently_reenumerated":False,
        "scope":"Necessary fixed pair00 hook quotient repair only. The complete 1024-input gauge rank and 605-source quotient scan are bound to primary receipts, while this audit independently checks Hom dimensions, two rank witnesses, coefficient order, mutation and algebraic composition with the earlier all-hook identity. No W320 gauge graph, other blocks/charges, or off-shell closure.",
    }
    out = BASE / "new_fermion320_gamma2_hook_independent_audit.json"
    out.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(out,sha(out))


if __name__ == "__main__":
    main()
