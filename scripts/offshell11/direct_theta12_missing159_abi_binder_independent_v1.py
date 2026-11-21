#!/usr/bin/env python3
"""Independent completeness and ABI binding for omitted six-line corrections."""
from __future__ import annotations

from hashlib import sha256
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
SAVED = BASE / "theta12_six_full_relaxed_complete_mod_v1.json"
ADJOINT = BASE / "theta12_six_missing159_allcopy_adjoint_audit_v1.json"
FORWARD = [BASE / f"theta12_six_missing159_{kind}_copy0_forward_canary_v1.json"
           for kind in ("84", "36", "126")]
SIGNED = BASE / "theta12_k7_signed_unsigned_basis_v1.json"
OLD = BASE / "theta12_j6_missing_family_support_independent_v1.json"
QUOTIENT = BASE / "theta12_six_full_relaxed_exact_independent_v1.json"
EXACT = BASE / "theta12_six_full_relaxed_exact_quotient_v1.json"
PRODUCER_BINDER = BASE / "theta12_six_missing159_abi_binding_v2.json"
OUT = BASE / "theta12_six_missing159_abi_binder_independent_v1.json"


def sha(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_bindings(doc: dict) -> None:
    for name, digest in doc.get("bindings", {}).items():
        assert sha(ROOT / name) == digest, name


def main() -> None:
    assert not OUT.exists()
    saved, adjoint, signed, old, quotient, exact, producer_binder = [json.loads(p.read_text()) for p in
        (SAVED, ADJOINT, SIGNED, OLD, QUOTIENT, EXACT, PRODUCER_BINDER)]
    forward = [json.loads(p.read_text()) for p in FORWARD]
    assert all(d["passed"] for d in (saved, adjoint, signed, old, quotient, exact, producer_binder, *forward))
    for doc in (adjoint, signed, producer_binder, *forward):
        check_bindings(doc)
    assert adjoint["bindings"][str(SAVED.relative_to(ROOT))] == sha(SAVED)
    assert signed["bindings"][str(SAVED.relative_to(ROOT))] == sha(SAVED)
    assert old["omitted_unique_source_columns"] == 237
    assert len(old["structural_zero_cases"]) == 12
    assert all(all(sector["source_required_factor_cells"] == 0
                   for sector in case["w_sectors"]) for case in old["structural_zero_cases"])
    assert adjoint["columns"] == len(saved["new_missing_labels"]) == 159
    assert adjoint["exact_real_imag_coefficient_checks"] == 71684
    expected = [(7,"84","84p",i) for i in range(47)] + \
               [(7,"84","84n",i) for i in range(47)] + \
               [(8,"36","36",i) for i in range(22)] + \
               [(8,"126","126",i) for i in range(43)]
    assert [tuple(x) for x in saved["new_missing_labels"]] == expected
    assert len(saved["new_missing_columns"]) == 159
    assert all(len(column) == 1172 for column in saved["new_missing_columns"])
    assert all(value[0] == 0 for column in saved["new_missing_columns"]
               for value in column[:428])
    assert all(value[0] == 0 for column in saved["new_missing_columns"]
               for value in column[1016:])
    # Full appended target has 178 complex j7 and 116 complex j8 coordinates.
    assert 1172 == 428 + 2*178 + 2*116 + 156
    assert producer_binder["first_selected_zero_checks"] == 159*428
    assert producer_binder["last_highgrade_zero_checks"] == 159*156
    assert producer_binder["middle_exact_coefficient_checks"] == adjoint["exact_real_imag_coefficient_checks"]
    assert adjoint["branch_checks"]["k7/84p"]["source_copies"] == 47
    assert adjoint["branch_checks"]["k7/84n"]["source_copies"] == 47
    assert adjoint["branch_checks"]["k8/36"]["source_copies"] == 22
    assert adjoint["branch_checks"]["k8/126"]["source_copies"] == 43
    assert 71684 == 94*(2*178) + 65*(2*178 + 2*116)
    assert signed["archived_unsigned_columns"] == 94
    assert signed["signed_swap_parity"] == (-1)**(7*5) == -1
    assert signed["source_seed_coefficient_checks"] > 5_000_000
    canaries = {}
    for kind, doc in zip(("84", "36", "126"), forward):
        assert doc["source_highest_copy"] == 0
        assert doc["physical_transport_records"] > 800_000
        delta = doc["positive_one_record_doubling_mutation"]["doubling_delta"]
        assert delta[0][0] != 0 and delta[1][0] == 0
        for name, control in doc["checked"].items():
            branch, grade, row = name.split("/")
            label = (doc["source_degree"], kind, branch, 0)
            index = expected.index(label)
            offset = 428 if grade == "j7" else 784
            local_row = int(row.removeprefix("row"))
            got = saved["new_missing_columns"][index][offset+2*local_row:offset+2*local_row+2]
            assert got == control["value"], (kind,name,got,control["value"])
            canaries[name] = got
    assert len(canaries) == 6
    for dual in exact["four_dual_sparse_rows"]:
        assert dual and all(0 <= row < 1172 for row, _ in dual)
    assert exact["correction_columns"] == 513
    assert quotient["passed"]
    result = {"schema": "strict330-six-missing159-abi-binder-independent-v1", "passed": True,
              "allcopy_physical_adjoint_coefficients": 71684,
              "source_labels": {"k7/84p":47,"k7/84n":47,"k8/36":22,"k8/126":43},
              "target_real_windows": {"old_selected":428,"full_j7":356,"full_j8":232,"high_j9_j10":156},
              "old_selected_window_zero_requires_prior_structural_receipt": True,
              "forward_copy0_controls": canaries,
              "signed_k7_94_coordinate_change": "uniform minus identity",
              "bound_sha256": {str(p.relative_to(ROOT)): sha(p) for p in
                               (SAVED, ADJOINT, SIGNED, OLD, QUOTIENT, EXACT, PRODUCER_BINDER, *FORWARD)},
              "scope": "Independent completeness/hash/normalization binding. All159 appended j7/j8 coefficients have a separate physical adjoint replay and six original-forward copy0 canaries; the old428 zero window is separately supported by prior structural receipt. The exact 513-column quotient arithmetic is independently certified elsewhere. This does not replay original-forward transport for all159 copies, nor establish a full first lift or physical quotient."}
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
