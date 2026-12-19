#!/usr/bin/env python3
"""Full-source h10/h12/h14 correction-clean rows on corrected14 source plane."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import nullspace, rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
NAMES = [
    "actual-image-curvature-fourform-grade10-h10-corrected-post-h8-two-row-binder-v3.json",
    "actual-image-curvature-fourform-grade10-h10-full17-row1-3-independent-v1.json",
    "actual-image-curvature-fourform-grade10-h10-row1-3-h12-joint-selected-independent-v1.json",
    "actual-image-curvature-fourform-grade10-h12-full21-row0-2-dual-independent-v1.json",
    "actual-image-curvature-fourform-grade10-h12-row0-2-necessary-independent-audit-v1.json",
    "actual-image-curvature-fourform-grade10-h14-full17-row2452-1641-independent-v1.json",
    "actual-image-curvature-fourform-grade10-h14-full17-row27031-5739-independent-v1.json",
    "actual-image-curvature-fourform-grade10-h14-two-row-necessary-independent-v1.json",
    "actual-image-curvature-fourform-grade10-full38-source-manifest.json",
]
OUT = BASE / "actual-image-curvature-fourform-grade10-corrected-later-four-row-chain-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def candidates(manifest, height):
    result = []
    for index, source in enumerate(manifest["ordered_columns"]):
        q, degree, explicit = source["q"], source["formal_degree"], source["s_power"]
        for radical in range(17):
            twice = q - 1 + radical - degree // 2
            if (0 <= degree - radical <= 16 and twice % 2 == 0
                    and twice // 2 >= explicit and radical + twice == height):
                result.append(index)
    return result


def source_row(receipt, height, manifest):
    entries = receipt["source_rows"]
    actual = [entry.get("index", entry.get("source_index")) for entry in entries]
    expected = candidates(manifest, height)
    assert actual == expected, (height, actual, expected)
    row = [0] * 38
    for entry, index in zip(entries, actual):
        row[index] = entry["raw_row_value"]
    return row, actual


def main():
    paths = [BASE / name for name in NAMES]
    h10, raw10, ambient10, raw12, ambient12, raw14a, raw14b, ambient14, manifest = [
        json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in (h10, raw10, ambient10, raw12, ambient12,
                                           raw14a, raw14b, ambient14, manifest))
    rows = []
    for height, receipt, literal in [
        (10, raw10, [1, 3]),
        (12, raw12, [0, 2]),
        (14, raw14a, [2452, 1641]),
        (14, raw14b, [27031, 5739]),
    ]:
        source, indices = source_row(receipt, height, manifest)
        rows.append({"height": height, "literal_row": literal,
                     "all_candidate_indices": indices, "full38_raw_source_row": source})
    assert len(rows[0]["all_candidate_indices"]) == 17
    assert len(rows[1]["all_candidate_indices"]) == 21
    assert all(len(item["all_candidate_indices"]) == 17 for item in rows[2:])
    assert ambient10["complete_h9_ambient_raw_weight_counts"] == [
        636, 24484, 186679, 477743, 477743]
    assert all(value for value in ambient12["all_six_ambient_corrections"].values())
    branches = {}
    for sign in ("plus", "minus"):
        basis = [[Fraction(x) for x in vector]
                 for vector in h10["branches"][sign]["corrected_full38_source_basis"]]
        assert len(basis) == rank(basis, 38) == 14
        projected = [[sum(item["full38_raw_source_row"][i] * vector[i] for i in range(38))
                      for vector in basis] for item in rows]
        ranks = [rank(projected[:j], 14) for j in range(1, 5)]
        assert ranks == [1, 2, 3, 4]
        kernel = nullspace(projected, 14)
        residual = [[sum(coeff[j] * basis[j][i] for j in range(14)) for i in range(38)]
                    for coeff in kernel]
        assert len(residual) == rank(residual, 38) == 10
        assert all(sum(item["full38_raw_source_row"][i] * vector[i] for i in range(38)) == 0
                   for item in rows for vector in residual)
        branches[sign] = {"corrected_start_dimension": 14,
                          "successive_extra_row_ranks": ranks,
                          "necessary_remaining_dimension": 10,
                          "corrected_full38_source_basis": [[str(x) for x in vector] for vector in residual]}
    result = {
        "schema": "p06-grade10-corrected-later-four-row-chain-v1",
        "passed": True,
        "scope": "Four full generic-source-coverage literal h10/h12/h14 target rows, each with independently complete same-row ambient correction zeros, have successive rank1,2,3,4 on the corrected post-h10 14D necessary source plane. New exact 10D necessary basis in both signs. Not a complete selector, nonzero-source or family verdict; further correction-clean rows may cut this plane.",
        "selected_rows": rows,
        "ambient_audit_reuse": {
            "h10_row1_to3": "complete h9 N1/N3/N5/N7/N9 independent full zeros",
            "h12_row0_to2": "complete h11 N1/N3/N5/N7/N9/N11 independent full zeros",
            "h14_two_rows": "complete h13 N1/N3/N5/N7/N9/N11/N13 independent full zeros each",
        },
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
    }
    OUT.write_text(json.dumps(result, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
