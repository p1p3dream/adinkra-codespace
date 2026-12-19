#!/usr/bin/env python3
"""Bind all eight correction-clean first-height-three rows to grade-eight source rank."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade8_h1_n0_type768_literal_independent_v1 import exact_rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
RANK = BASE / "actual-image-curvature-fourform-grade8-full47-allcharge-remote-rank-v1.json"
H1 = BASE / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-first-necessary-binder-independent-v1.json"
FIVE = BASE / "actual-image-curvature-fourform-grade8-h3-five-row-necessary-binder-v1.json"
CIRCUITS = BASE / "actual-image-curvature-fourform-grade8-h3-three-primitive-n0-circuits-v1.json"
DUALS = BASE / "actual-image-curvature-fourform-grade8-h3-three-primitive-circuit-duals-independent-v1.json"
SCREEN = BASE / "actual-image-curvature-fourform-grade8-h3-three-primitive-circuits-n2-raw-screen-v1.json"
N2 = BASE / "actual-image-curvature-fourform-grade8-h3-three-primitive-circuits-n2-independent-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade8-h3-full8-necessary-binder-v1.json"
SOURCE_INDICES = (17, 18, 19, 20, 21, 34, 35, 36)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    rank, h1, five, circuits, duals, screen, n2 = [json.loads(path.read_text())
        for path in (RANK, H1, FIVE, CIRCUITS, DUALS, SCREEN, N2)]
    assert all(item["passed"] for item in (rank, h1, five, circuits, duals, screen, n2))
    assert five["selected_necessary_source_dimensions"] == [44, 43, 42, 41, 40, 39, 38]
    assert circuits["primitive_source_exact_rank"] == 5
    assert len(duals["rows"]) == 3
    assert len(screen["entries"]) == 15
    assert all(item["first_nonzero_raw_weight_basis"] is None
               for item in screen["entries"] if "sector" in item)
    assert len(n2["entries"]) == 12
    assert [item["raw_target_weight_columns"] for item in n2["entries"]] == [836, 1733, 836, 1733] * 3
    assert all(item["all_rows_zero"] for item in n2["entries"])
    rows = []
    paths = [RANK, H1, FIVE, CIRCUITS, DUALS, SCREEN, N2]
    for output in five["literal_rows"]:
        assert output[0] == 0
        path = BASE / f"actual-image-curvature-fourform-grade8-h3-row0-{output[1]}-first-necessary-independent-v2.json"
        data = json.loads(path.read_text())
        assert data["passed"] and data["literal_row"] == output
        assert data["N2_complete_raw_target_weight_columns"] == 5138
        assert data["N0_type768_real_imag_zero_checks"] == 48
        row = [Fraction(0)] * 47
        for index, value in data["source_values"]:
            row[index] = Fraction(value)
        rows.append(row)
        paths.append(path)
    for dual, response in zip(duals["rows"], circuits["primitive_source_responses"][2:]):
        assert [item[0] for item in dual["source_values"]] == list(SOURCE_INDICES)
        row = [Fraction(0)] * 47
        for index, value in dual["source_values"]:
            row[index] = Fraction(value)
        assert [row[index] for index in SOURCE_INDICES[:5]] == [Fraction(x) for x in response]
        rows.append(row)
    assert exact_rank([[row[index] for index in SOURCE_INDICES] for row in rows]) == 8
    branch_ranks = {}
    for branch in ("plus", "minus"):
        C = [item["row"] for item in rank["branches"][branch]["C_witnesses"]]
        h1_row = [0] * 47
        h1_row[28] = 1
        prefix = C + [h1_row]
        ranks = [exact_rank(C), exact_rank(prefix)]
        for row in rows:
            prefix.append(row)
            ranks.append(exact_rank(prefix))
        assert ranks == list(range(3, 13))
        branch_ranks[branch] = ranks
    result = {
        "schema": "p06-grade8-h3-full8-necessary-binder-v1",
        "passed": True,
        "literal_rows": five["literal_rows"],
        "N0_null_circuits": circuits["circuits"],
        "h3_source_indices": list(SOURCE_INDICES),
        "h3_source_exact_rank": 8,
        "ranks_by_branch": branch_ranks,
        "selected_necessary_source_dimensions": list(range(44, 34, -1)),
        "N2_raw_target_weight_columns_per_circuit": 5138,
        "N0_type768_complex_columns_per_literal_row": 24,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, Path(__file__))},
        "scope": "All eight first-height-three source directions are excluded by selected correction-clean rows, leaving 35 source dimensions after C_sigma and h1. Later heights, full selector compatibility, mixed grades, other parents and off-shell irreducibility remain open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), branch_ranks)


if __name__ == "__main__":
    main()
