#!/usr/bin/env python3
"""Independent modular audit of the recorded grade-eight exclusion binder."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
BINDER = BASE / "actual-image-curvature-fourform-grade8-recorded47-strict-family-exclusion-binder-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade8-recorded47-final-independent-audit-v1.json"
PRIMES = (1000000007, 1000000009)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank_mod(rows, prime):
    echelon = {}
    for original in rows:
        row = {i: int(x) % prime for i, x in enumerate(original) if int(x) % prime}
        while row:
            lead = min(row)
            if lead not in echelon:
                inverse = pow(row[lead], -1, prime)
                echelon[lead] = {i: x * inverse % prime for i, x in row.items()}
                break
            factor = row.pop(lead)
            for i, x in echelon[lead].items():
                if i != lead:
                    value = (row.get(i, 0) - factor * x) % prime
                    if value:
                        row[i] = value
                    else:
                        row.pop(i, None)
    return len(echelon)


def main():
    assert not OUT.exists()
    binder = json.loads(BINDER.read_text())
    assert binder["passed"] and binder["recorded_source_channels"] == 47
    assert binder["finite_model_nonzero_coefficient_kernel_excluded"]
    receipts = {}
    direct_inputs = {}
    for relative, expected in binder["input_sha256"].items():
        path = ROOT / relative
        assert path.is_file() and digest(path) == expected, relative
        if path.suffix != ".json":
            continue
        data = json.loads(path.read_text())
        assert data["passed"], relative
        receipts[path.name] = data
        for child_relative, child_expected in data.get("input_sha256", {}).items():
            child = ROOT / child_relative
            assert child.is_file(), child_relative
            if child_relative not in direct_inputs:
                direct_inputs[child_relative] = digest(child)
            assert direct_inputs[child_relative] == child_expected, child_relative

    source = receipts["actual-image-curvature-fourform-grade8-full47-source-manifest-independent-v1.json"]
    assert source["complete_channel_count"] == 47
    rank = receipts["actual-image-curvature-fourform-grade8-full47-allcharge-remote-rank-v1.json"]
    vector_receipts = sorted((name, data) for name, data in receipts.items()
                             if "nonzero_source_values" in data)
    assert len(vector_receipts) == 44
    terminal_name = "actual-image-curvature-fourform-grade8-h11-row0-2-full47-dual-v1.json"
    terminal_data = dict(vector_receipts)[terminal_name]
    assert terminal_data["nonzero_source_values"] == [[0, "28385280"]]

    def vector(data):
        assert data["source_channels_checked"] == 47
        row = [0] * 47
        for index, value in data["nonzero_source_values"]:
            assert row[index] == 0
            row[index] = int(value)
        return row

    prior_rows = [vector(data) for name, data in vector_receipts if name != terminal_name]
    terminal_row = vector(terminal_data)
    modular_ranks = {}
    for branch in ("plus", "minus"):
        constrained = [item["row"] for item in rank["branches"][branch]["C_witnesses"]]
        assert len(constrained) == 3
        modular_ranks[branch] = {}
        for prime in PRIMES:
            before = rank_mod(constrained + prior_rows, prime)
            after = rank_mod(constrained + prior_rows + [terminal_row], prime)
            assert (before, after) == (46, 47)
            modular_ranks[branch][str(prime)] = [before, after]

    expected = {
        "n2-independent": [836, 1733, 836, 1733],
        "n4-indexed": [13286, 25932, 13286, 25932],
        "n4-independent": [13286, 25932, 13286, 25932],
        "n6-full-weight-screen": [57415, 110271, 57415, 110271],
        "n6-independent": [57415, 110271, 57415, 110271],
        "n8-bounded-200000": [91345, 174762, 91345, 174762],
        "n8-chevalley-200000": [91345, 174762, 91345, 174762],
        "n10-bounded-120000": [57415, 110271, 57415, 110271],
        "n10-symmetric-120000": [57415, 110271, 57415, 110271],
    }
    names = {
        "n2-independent": "actual-image-curvature-fourform-grade8-h7-row0-2-n2-independent-v1.json",
        "n4-indexed": "actual-image-curvature-fourform-grade8-h7-input0-output2-n4-indexed-v1.json",
        "n4-independent": "actual-image-curvature-fourform-grade8-h7-input0-output2-n4-independent-v1.json",
        "n6-full-weight-screen": "actual-image-curvature-fourform-grade8-h7-row0-2-n6-full-weight-screen-v1.json",
        "n6-independent": "actual-image-curvature-fourform-grade8-h7-row0-2-n6-independent-v1.json",
        "n8-bounded-200000": "actual-image-curvature-fourform-grade8-h9-row0-2-n8-bounded-200000-v1.json",
        "n8-chevalley-200000": "actual-image-curvature-fourform-grade8-h9-row0-2-n8-chevalley-200000-v1.json",
        "n10-bounded-120000": "actual-image-curvature-fourform-grade8-h11-row0-2-n10-bounded-120000-v1.json",
        "n10-symmetric-120000": "actual-image-curvature-fourform-grade8-h11-row0-2-n10-symmetric-120000-v1.json",
    }
    checked = {}
    for label, name in names.items():
        data = receipts[name]
        rows = [item for item in data["entries"] if "sector" in item]
        counts = [item.get("raw_target_weight_columns",
                           item.get("target_weight_columns_scanned_until_first_hit")) for item in rows]
        assert counts == expected[label], label
        assert all(item.get("all_rows_zero", True) and
                   item.get("first_nonzero_raw_weight_basis") is None for item in rows), label
        if label == "n8-chevalley-200000" or label == "n10-symmetric-120000":
            assert data["complete_raw_target_weight_zero"], label
        checked[label] = sum(counts)
    n0 = receipts["actual-image-curvature-fourform-grade8-h7-row0-2-n0-type768-screen-v1.json"]
    assert n0["N0_relevant_type768_zero"] and n0["N0_type768_complex_columns_checked"] == 24
    assert checked["n8-chevalley-200000"] == 532214
    assert checked["n10-symmetric-120000"] == 335372

    report = {
        "schema": "p06-grade8-recorded47-final-independent-audit-v1",
        "passed": True,
        "recorded_source_channels": 47,
        "selected_source_rows": 44,
        "modular_ranks_by_branch": modular_ranks,
        "complete_correction_columns_by_receipt": checked,
        "N0_relevant_complex_columns": 24,
        "verified_binder_inputs": len(binder["input_sha256"]),
        "verified_json_receipts": len(receipts),
        "verified_direct_input_files": len(direct_inputs),
        "input_sha256": {str(path.relative_to(ROOT)): digest(path)
                         for path in (BINDER, Path(__file__))},
        "scope": "Independent modular rank and complete raw correction audit of the recorded 47-channel homogeneous strict regular-G4 grade-eight finite model at normalized nonnull momentum. No universal parent or irreducibility claim.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(digest(OUT), modular_ranks)


if __name__ == "__main__":
    main()
