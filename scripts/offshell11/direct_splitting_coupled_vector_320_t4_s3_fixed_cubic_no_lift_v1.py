#!/usr/bin/env python3
"""Bind the exact theta-nine separator to the complete relevant theta-ten inventory."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
DUAL = BASE / "coupled_vector_320_t4_s3_grade4_full275_exact_separator_v1.json"
CHARACTER = BASE / "theta10_full_character_independent_audit.json"
VECTOR_MANIFEST = BASE / "coupled_vector_320_theta10_k45_highest_manifest_v1.json"
FAMILY = BASE / "coupled_vector_320_t4_s2_joint_grade45_full_family_audit_v1.json"
K4 = [BASE / f"coupled_vector_320_t4_s3_k4_old_{branch}_grade3_dual_image_v1.json"
      for branch in ("36", "84p", "84n", "126")]
K4 += [BASE / "coupled_vector_320_t4_s3_k4_vector_scalar_grade3_dual_v1.json",
       BASE / "coupled_vector_320_t4_s3_k4_vector9_grade3_dual_v1.json"]
OUT = BASE / "coupled_vector_320_t4_s3_fixed_cubic_no_lift_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def audit_inputs(data):
    bad = []
    for name, digest in (data.get("bindings", {}) |
                         data.get("input_sha256", {})).items():
        path = ROOT / name
        if not path.exists() or sha(path) != digest:
            bad.append(name)
    return bad


def main():
    dual, character, vector, family = [json.loads(path.read_text())
                                       for path in (DUAL, CHARACTER,
                                                    VECTOR_MANIFEST, FAMILY)]
    assert all(d["passed"] for d in (dual, character, vector, family))
    assert dual["annihilated_source_columns"] == 275
    assert dual["additional_zero_vector_scalar_columns"] == 10
    assert dual["all_column_pairings_zero"]
    assert dual["dual_residual_value"][0] != 0
    assert family["physical_k5_k6_channels"] == 285
    assert family["explicit_image_channels"] == 275
    source = character["theta10_source_by_radical_degree"]
    assert [source[str(k)]["physical_total"] for k in (4, 5, 6)] == [118, 130, 118]
    assert [(source[str(k)]["36"], source[str(k)]["84"], source[str(k)]["126"])
            for k in (4, 5, 6)] == [(24, 32, 30), (24, 34, 38), (24, 32, 30)]
    entries = {(item["radical_degree"], item["external_type"]): item["multiplicity"]
               for item in vector["entries"]}
    assert entries[4, "scalar"] == 2 and entries[4, "vector9"] == 10
    assert entries[5, "scalar"] == 5 and entries[5, "vector9"] == 13
    receipts = [json.loads(path.read_text()) for path in K4]
    assert all(item["passed"] and item["grade3_invariant_rows"] == 100
               for item in receipts)
    expected = [24, 32, 32, 30, 4, 10]
    assert [len(item["columns"]) for item in receipts] == expected
    assert sum(expected) == 132
    assert all(item["dual_integer_multiplier"] == 704 for item in receipts)
    assert all(item["dual_response_times_common"] == 0
               for receipt in receipts for item in receipt["columns"])
    assert [item["branch"] for item in receipts[:4]] == ["36", "84p", "84n", "126"]
    seen = set()
    for branch, receipt in zip(("36", "84p", "84n", "126"), receipts[:4]):
        copies = {item["copy"] for item in receipt["columns"]}
        assert copies == set(range(len(receipt["columns"])))
        seen.update(f"old_k4_{branch}_copy{i}" for i in copies)
    seen.update(item["label"] for receipt in receipts[4:]
                for item in receipt["columns"])
    assert len(seen) == 132
    paths = (DUAL, CHARACTER, VECTOR_MANIFEST, FAMILY, *K4, Path(__file__))
    stale = {str(path.relative_to(ROOT)): audit_inputs(json.loads(path.read_text()))
             for path in paths if path != Path(__file__)}
    assert not any(stale.values()), stale
    # One theta derivative changes radical degree by zero or minus one.
    target_grades = {4, 5}
    relevant = {k for k in range(11) if target_grades & {k - 1, k}}
    assert relevant == {4, 5, 6}
    report = {
        "schema": "coupled-vector-320-t4-s3-fixed-cubic-no-lift-v1",
        "passed": True,
        "old_k4_channels": 118,
        "vector_k4_channels": 14,
        "k5_k6_channels": 285,
        "complete_relevant_invariant_theta10_channels": 417,
        "annihilated_relevant_channels": 417,
        "dual_support_size": dual["dual_support_size"],
        "dual_residual_value": dual["dual_residual_value"],
        "relevant_source_radical_grades": sorted(relevant),
        "source_input_stale": 0,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in paths},
        "proof_scope": "For the displayed fixed cubic source and the coupled four-form/vector projected equation at the t4s3 coefficient, the exact 35-support target dual is nonzero on the defect and annihilates every Spin9-invariant theta-ten correction channel of radical grades 4,5,6. Other source grades cannot reach its grade-four/five target support under one ordinary theta derivative. The theta-ten character and vector highest manifest prove the 132+285 channel count. With the transverse Spin9 fixing the momentum family and the operator equivariant, averaging any putative correction gives an invariant one; hence no polynomial fourth-order correction to this fixed lower representative exists in this coupled parent.",
        "boundary": "This excludes this fixed cubic representative, not every cubic representative, not the complete coupled kernel or any broader parent, and not 11D off-shell irreducibility. It does not address nonlocal or singular corrections outside the polynomial source category.",
    }
    OUT.write_text(json.dumps(report, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT), report["annihilated_relevant_channels"])


if __name__ == "__main__":
    main()
