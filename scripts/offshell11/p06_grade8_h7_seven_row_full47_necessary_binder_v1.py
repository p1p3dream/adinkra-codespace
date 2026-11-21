#!/usr/bin/env python3
"""Bind seven correction-clean grade-eight h7 rows on all 47 source channels."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade8_h1_n0_type768_literal_independent_v1 import exact_rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade8-h7-seven-row-full47-necessary-binder-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(name, paths):
    path = BASE / name
    paths.append(path)
    data = json.loads(path.read_text())
    assert data["passed"]
    return data


def vector(data):
    assert data["source_channels_checked"] == 47
    row = [Fraction(0)] * 47
    for index, value in data["nonzero_source_values"]:
        row[index] = Fraction(value)
    return row


def main():
    assert not OUT.exists()
    paths = []
    rank = load("actual-image-curvature-fourform-grade8-full47-allcharge-remote-rank-v1.json", paths)
    first = load("actual-image-curvature-fourform-grade8-h7-row0-296-full47-necessary-binder-v1.json", paths)
    assert first["selected_necessary_source_dimension_after_h7_row"] == 22
    partial = load("actual-image-curvature-fourform-grade8-h7-partial10-input0-outputs-v1.json", paths)
    extra_n0 = load("actual-image-curvature-fourform-grade8-h5-two-additional-n0-independent-v1.json", paths)
    rows = []
    for output in (296, 872, 10646, 386, 32771, 920, 38507):
        h7 = load(f"actual-image-curvature-fourform-grade8-h7-row0-{output}-full47-dual-probe-h7-v1.json", paths)
        n6 = load(f"actual-image-curvature-fourform-grade8-h7-row0-{output}-n6-full-weight-screen-v1.json", paths)
        n4_prefix = "h7" if output in (920, 38507) else "h5"
        n4 = load(f"actual-image-curvature-fourform-grade8-{n4_prefix}-input0-output{output}-n4-indexed-v1.json", paths)
        n4_audit = load(f"actual-image-curvature-fourform-grade8-{n4_prefix}-input0-output{output}-n4-independent-v1.json", paths)
        assert h7["literal_row"] == [0, output] and h7["radical_height"] == 7
        assert n6["row"] == [0, output] and n6["full_raw_target_weight_basis_zero"]
        assert [entry["target_weight_columns_scanned_until_first_hit"]
                for entry in n6["entries"]] == [57415, 110271, 57415, 110271]
        assert all(entry["first_nonzero_raw_weight_basis"] is None for entry in n6["entries"])
        assert n4["literal_row"] == [0, output] and n4["full_raw_target_weight_basis_zero"]
        assert all(entry["all_rows_zero"] for entry in n4_audit["entries"])
        if output in (386, 32771):
            n2 = load(f"actual-image-curvature-fourform-grade8-h5-row0-{output}-n2-independent-v1.json", paths)
            assert [entry["raw_target_weight_columns"] for entry in n2["entries"]] == [836, 1733, 836, 1733]
            assert all(entry["all_rows_zero"] for entry in n2["entries"])
            n0 = next(item for item in extra_n0["rows"] if item["literal_row"] == [0, output])
            assert n0["N0_type768_complex_columns_checked"] == 24
            assert n0["N0_type768_real_imag_zero_checks"] == 48
        else:
            lower = load(f"actual-image-curvature-fourform-grade8-h3-row0-{output}-first-necessary-independent-v2.json", paths)
            assert lower["N2_complete_raw_target_weight_columns"] == 5138
            assert lower["N0_type768_complex_columns_checked"] == 24
        row = vector(h7)
        for item in partial["rows"]:
            expected = Fraction(dict(item["full_output_numerator"]).get(output, 0), item["denominator"])
            assert row[item["source_index"]] == expected
        rows.append(row)

    h1 = vector(load("actual-image-curvature-fourform-grade8-h1-row0-36851-full47-dual-probe-v1.json", paths))
    h3 = []
    for output in (296, 872, 920, 10646, 38507):
        suffix = "dual" if output == 296 else "linear-dual"
        h3.append(vector(load(f"actual-image-curvature-fourform-grade8-h3-row0-{output}-full47-{suffix}-probe-v1.json", paths)))
    for index in range(1, 4):
        h3.append(vector(load(f"actual-image-curvature-fourform-grade8-h3-circuit{index}-full47-linear-dual-probe-v1.json", paths)))
    h5 = []
    for output in (296, 872, 10646, 386, 32771):
        suffix = "dual" if output == 296 else "linear-dual"
        h5.append(vector(load(f"actual-image-curvature-fourform-grade8-h5-row0-{output}-full47-{suffix}-probe-v1.json", paths)))
    for index in range(1, 8):
        h5.append(vector(load(f"actual-image-curvature-fourform-grade8-h5-circuit{index}-full47-linear-dual-probe-v1.json", paths)))
    branch_ranks = {}
    for branch in ("plus", "minus"):
        C = [item["row"] for item in rank["branches"][branch]["C_witnesses"]]
        base = C + [h1] + h3 + h5
        assert [exact_rank(base + rows[:n]) for n in range(8)] == [24, 25, 26, 27, 28, 29, 30, 31]
        branch_ranks[branch] = [24, 25, 26, 27, 28, 29, 30, 31]
    result = {
        "schema": "p06-grade8-h7-seven-row-full47-necessary-binder-v1",
        "passed": True,
        "literal_rows": [[0, 296], [0, 872], [0, 10646], [0, 386], [0, 32771], [0, 920], [0, 38507]],
        "source_channels_checked_per_row": 47,
        "N6_raw_target_weight_columns_checked_per_row": 335372,
        "ranks_by_branch_after_h5": branch_ranks,
        "selected_necessary_source_dimension_after_seven_h7_rows": 16,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, Path(__file__))},
        "scope": "Seven selected full-47 h7 source rows with exact raw N6, N4, N2, N0 correction vanishing. Independent N6 replay, full h7 selector, other grades and irreducibility remain open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), branch_ranks)


if __name__ == "__main__":
    main()
