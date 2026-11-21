#!/usr/bin/env python3
"""Bind one h7 N0-null circuit after independent N6 and lower checks."""

import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade8-h7-circuit1-full47-necessary-binder-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    names = [
        "actual-image-curvature-fourform-grade8-h7-seven-row-full47-necessary-binder-v2.json",
        "actual-image-curvature-fourform-grade8-h7-circuit1-source-rank-preflight-v1.json",
        "actual-image-curvature-fourform-grade8-h7-circuit1-full47-linear-dual-probe-h7-v1.json",
        "actual-image-curvature-fourform-grade8-h7-circuit1-n6-full-weight-screen-v1.json",
        "actual-image-curvature-fourform-grade8-h7-circuit1-n6-independent-v1.json",
        "actual-image-curvature-fourform-grade8-h5-seven-n0-circuits-v1.json",
    ]
    paths = [BASE / name for name in names]
    prior, ranks, source, n6, n6_audit, n0 = [json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in (prior, ranks, source, n6, n6_audit, n0))
    assert prior["selected_necessary_source_dimension_after_seven_h7_rows"] == 16
    assert ranks["circuit_index"] == 1
    assert ranks["ranks_by_branch"] == {"plus": [24, 31, 32], "minus": [24, 31, 32]}
    assert source["selected_row"] == n0["circuits"][0]
    assert n6["selected_row"] == source["selected_row"] == n6_audit["selected_row"]
    assert n6["full_raw_target_weight_basis_zero"]
    assert [item["target_weight_columns_scanned_until_first_hit"] for item in n6["entries"]] == [57415, 110271, 57415, 110271]
    assert [item["raw_target_weight_columns"] for item in n6_audit["entries"]] == [57415, 110271, 57415, 110271]
    assert all(item["all_rows_zero"] for item in n6_audit["entries"])
    for layer, counts, producer_suffix in (("n4", [13286, 25932, 13286, 25932], "indexed"),
                                           ("n2", [836, 1733, 836, 1733], "raw-screen")):
        producer_path = BASE / f"actual-image-curvature-fourform-grade8-h5-circuit1-{layer}-{producer_suffix}-v1.json"
        audit_path = BASE / f"actual-image-curvature-fourform-grade8-h5-circuit1-{layer}-independent-v1.json"
        producer, audit = [json.loads(path.read_text()) for path in (producer_path, audit_path)]
        assert producer["passed"] and audit["passed"]
        assert [item["target_weight_columns_scanned_until_first_hit"] for item in producer["entries"] if "sector" in item] == counts
        assert [item["raw_target_weight_columns"] for item in audit["entries"]] == counts
        assert all(item["all_rows_zero"] for item in audit["entries"])
        paths.extend((producer_path, audit_path))
    result = {
        "schema": "p06-grade8-h7-circuit1-full47-necessary-binder-v1",
        "passed": True,
        "selected_row": source["selected_row"],
        "ranks_by_branch_after_seven_literals": {"plus": [31, 32], "minus": [31, 32]},
        "selected_necessary_source_dimension_after_circuit1": 15,
        "N6_independent_raw_columns_checked": 335372,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, Path(__file__))},
        "scope": "One full-47 h7 N0-null circuit with independent complete raw N6, N4, N2 and N0 checks. Other h7 circuits, full selector and irreducibility remain open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
