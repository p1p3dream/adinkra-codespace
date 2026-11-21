#!/usr/bin/env python3
"""Bind the bounded one-copy W1408 non-old second-jet obstruction."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
FIRST = BASE / "w1408_full_firstjet_nonold_quotient_v1.json"
JOINT = BASE / "w1408_nonold_joint_source_screen_v2.json"
SECOND = BASE / "w1408_pair_return_secondjet_screen_v1.json"
RECURRENCE = BASE / "w1408_pair_const_secondjet_relation_v1.json"
MOMENTUM = BASE / "w1408_momentum_return_old_factor_v1.json"
ORBIT = BASE / "w1408_nonold_functional_orbit_v1.json"
OUT = BASE / "w1408_onecopy_secondjet_binder_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    paths = (FIRST, JOINT, SECOND, RECURRENCE, MOMENTUM, ORBIT)
    first, joint, second, recurrence, momentum, orbit = [
        json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in
               (first, joint, second, recurrence, momentum, orbit))
    assert first["full_nonold_quotient_exact_rank"] == 11
    assert orbit["exact_orbit_rank"] == 1120
    assert momentum["sparse_cells_checked"] == 11520
    types = {}
    for name in ("form2", "form3", "hook2", "hook3"):
        j = joint["physical_joint_source_screen"][name]
        s = second["physical_secondjet_screen"][name]
        r = recurrence["physical_input_replay"][name]
        assert j["first_quotient_response_difference"] is None
        assert s["exact_rank_against_six_row_nonold_dual"] == 1
        assert s["selected_witnesses"][0]["row_times_180"][0] == 0
        assert s["selected_witnesses"][0]["row_times_180"][1] != 0
        assert r["first_recurrence_difference"] is None
        assert r["nonzero_constant_return_rows"] > 0
        assert r["physical_generator_charge_rows_checked"] == {
            "form2": 1760, "form3": 5280,
            "hook2": 19360, "hook3": 58080,
        }[name]
        types[name] = {
            "constant_source_pair_return_equals_matched_linear_constant_return": True,
            "old_overlap_linear_pair_return_nonold_quotient_zero": True,
            "matched_linear_pair_return_equals_negative_constant_source_constant_return": True,
            "nonzero_secondjet_witness_scaled_180": s["selected_witnesses"][0]["row_times_180"][1],
            "all_physical_rows_checked_for_recurrence": r["physical_generator_charge_rows_checked"],
        }
    report = {
        "schema": "direct-p04-w1408-onecopy-secondjet-binder-v1",
        "passed": True,
        "source_types_with_constant_channel": types,
        "algebra": "For one W1408 copy, write c0 for constant-return coefficient, c1 for pair-gamma derivative-return coefficient, b for a constant-source coefficient, a_m for its matched degree-one-source coefficient, and a_k for the old-overlap source direction. Modulo old BF, first-jet cancellation gives c0*a_m+c1*b=0; all other degree-one quotient directions vanish when c0 is nonzero. The second jet is c1*a_m*Q_pair(m) because Q_pair(k)=0 and the momentum-contraction return factors through old BF. Q_pair(m)=-Q_const(basis_const) is nonzero on a physical input. Hence if c0*c1*b is nonzero, the second jet cannot vanish. If c0=0, first-jet cancellation already forces c1*b=0. These equations hold independently in each direct-sum physical auxiliary source copy.",
        "conclusion": "In a single W1408 copy with source and return polynomial degrees at most one and no other non-old cancellation, a nonzero constant source cannot coexist with a nonzero pair-gamma derivative return while its old-A3 composition remains in the old-BF image through degree two.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, Path(__file__))},
        "scope": "Fixed p=e0 necessary quotient obstruction for the specified one-copy bounded local ansatz. It does not exclude multiple W1408 copies, higher-degree source/return maps, compensators, altered arrows, or irreducibility of the 11D superfield. A nonzero witness at this momentum suffices to rule out a proposed global polynomial identity in this bounded ansatz.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(types))


if __name__ == "__main__":
    main()
