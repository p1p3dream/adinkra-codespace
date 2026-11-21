#!/usr/bin/env python3
"""Independent correction-clean h14 two-row selected necessary gate."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRODUCER = BASE / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json"
PRIOR = BASE / "actual-image-curvature-fourform-grade10-h10-row1-3-h12-joint-selected-binder-v1.json"
RAW = tuple(BASE / name for name in (
    "actual-image-curvature-fourform-grade10-h14-full17-row2452-1641-independent-v1.json",
    "actual-image-curvature-fourform-grade10-h14-full17-row27031-5739-independent-v1.json"))
SOURCE = BASE / "actual-image-curvature-fourform-grade10-full38-stream-rank.json"
CONTROLS = tuple(BASE / f"actual-image-curvature-fourform-grade10-h14-h13-row{literal}-unrestricted-controls-independent-v1.json"
                 for literal in ("2452-1641", "27031-5739"))
CORRECTIONS = tuple(BASE / f"actual-image-curvature-fourform-grade10-h14-h13-n{n}-row{literal}-independent-audit-v2.json"
                    for literal in ("2452-1641", "27031-5739") for n in (11, 13))
LOWER = BASE / "actual-image-curvature-fourform-grade14-h10-two-row-necessary-independent-audit.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-independent-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(rows):
    matrix = [[Fraction(x) for x in row] for row in rows]
    if not matrix:
        return 0
    pivot = 0
    for col in range(len(matrix[0])):
        hit = next((r for r in range(pivot, len(matrix)) if matrix[r][col]), None)
        if hit is None:
            continue
        matrix[pivot], matrix[hit] = matrix[hit], matrix[pivot]
        scale = matrix[pivot][col]
        matrix[pivot] = [x / scale for x in matrix[pivot]]
        for r in range(pivot + 1, len(matrix)):
            factor = matrix[r][col]
            if factor:
                matrix[r] = [x - factor * y for x, y in zip(matrix[r], matrix[pivot])]
        pivot += 1
        if pivot == len(matrix):
            break
    return pivot


def target_row(item):
    row = [0] * 38
    for entry in item["source_rows"]:
        row[entry["source_index"]] = entry["raw_row_value"]
    return row


def main():
    assert not OUT.exists()
    paths = (PRODUCER, PRIOR, *RAW, SOURCE, *CONTROLS, *CORRECTIONS, LOWER)
    producer, prior, first, second, source, control1, control2, n11a, n13a, n11b, n13b, lower = [
        json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in
               (producer, prior, first, second, source, control1, control2,
                n11a, n13a, n11b, n13b, lower))
    for name, digest in producer["input_sha256"].items():
        assert sha(ROOT / name) == digest
    assert lower["N9_raw_target_weight_columns_each_row"] == 477743
    for correction, count in ((n11a, 186679), (n11b, 186679),
                              (n13a, 24484), (n13b, 24484)):
        assert correction["passed"]
        assert sum(row["raw_target_weight_columns"] for row in correction["entries"]) == count
        assert all(row["all_rows_zero"] for row in correction["entries"])
    for controls in (control1, control2):
        assert [len(row["radical_word"]) for row in controls["controls"]] == [11, 13]
        assert all(Fraction(row["exact_unrestricted_row"][0]) != 0
                   for row in controls["controls"])
    raw_rows = [target_row(first), target_row(second)]
    branches = {}
    for branch in ("plus", "minus"):
        old = [[Fraction(x) for x in vector]
               for vector in prior["branches"][branch]["remaining_source_basis"]]
        assert len(old) == 13 and rank(old) == 13
        projected = [[sum(row[i] * vector[i] for i in range(38)) for vector in old]
                     for row in raw_rows]
        assert rank(projected) == 2
        assert [[str(x) for x in row] for row in projected] == producer["branches"][branch]["projected_rows_on_selected13"]
        remaining = [[Fraction(x) for x in vector]
                     for vector in producer["branches"][branch]["remaining_full38_source_basis"]]
        assert len(remaining) == 11 and rank(remaining) == 11
        assert all(sum(row[i] * vector[i] for i in range(38)) == 0
                   for row in raw_rows for vector in remaining)
        image = [[sum(Fraction(witness["row"][i]) * vector[i] for i in range(38))
                  for vector in remaining]
                 for witness in source["branches"][branch]["image_witnesses"]]
        assert rank(image) == 3
        branches[branch] = {"prior_selected_source_dimension": 13,
                            "two_h14_literal_rows_rank": 2,
                            "selected_source_dimension_after": 11,
                            "nonnull_fhat_image_rank_after": 3}
    report = {"schema": "p06-grade10-h14-two-row-necessary-independent-v1",
              "passed": True, "branches": branches,
              "new_h13_raw_weight_counts_each_row": {"N11": 186679, "N13": 24484},
              "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
              "scope": "Two complete correction-clean necessary h14 literal rows on the prior selected13D grade-ten family, with independently replayed all17 raw sources, full N13+sN11 raw type768 zeros and unrestricted controls on each row, and inherited same-row N9/N7/N5/N3/N1 zeros. Exact selected13-to11 both branches; normalized-nonnull Fhat image remains rank three. No full selector or grade-ten no-go claim."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
