#!/usr/bin/env python3
"""Independent correction-clean h14 first-row selected necessary gate."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRODUCER = BASE / "actual-image-curvature-fourform-grade10-h14-first-row-necessary-binder-v1.json"
PRIOR = BASE / "actual-image-curvature-fourform-grade10-h10-row1-3-h12-joint-selected-independent-v1.json"
PRIOR_BASIS = BASE / "actual-image-curvature-fourform-grade10-h10-row1-3-h12-joint-selected-binder-v1.json"
TARGET = BASE / "actual-image-curvature-fourform-grade10-h14-full17-row2452-1641-independent-v1.json"
SOURCE = BASE / "actual-image-curvature-fourform-grade10-full38-stream-rank.json"
N11 = BASE / "actual-image-curvature-fourform-grade10-h14-h13-n11-row2452-1641-independent-audit-v2.json"
N13 = BASE / "actual-image-curvature-fourform-grade10-h14-h13-n13-row2452-1641-independent-audit-v2.json"
CONTROLS = BASE / "actual-image-curvature-fourform-grade10-h14-h13-row2452-1641-unrestricted-controls-independent-v1.json"
LOWER = BASE / "actual-image-curvature-fourform-grade14-h10-two-row-necessary-independent-audit.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h14-first-row-necessary-independent-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(rows):
    matrix = [[Fraction(value) for value in row] for row in rows]
    if not matrix:
        return 0
    pivot = 0
    for col in range(len(matrix[0])):
        hit = next((r for r in range(pivot, len(matrix)) if matrix[r][col]), None)
        if hit is None:
            continue
        matrix[pivot], matrix[hit] = matrix[hit], matrix[pivot]
        divisor = matrix[pivot][col]
        matrix[pivot] = [x / divisor for x in matrix[pivot]]
        for row in range(pivot + 1, len(matrix)):
            factor = matrix[row][col]
            if factor:
                matrix[row] = [x - factor * y for x, y in zip(matrix[row], matrix[pivot])]
        pivot += 1
        if pivot == len(matrix):
            break
    return pivot


def main():
    assert not OUT.exists()
    paths = (PRODUCER, PRIOR, PRIOR_BASIS, TARGET, SOURCE, N11, N13, CONTROLS, LOWER)
    producer, prior, prior_basis, target, source, n11, n13, controls, lower = [json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in (producer, prior, prior_basis, target, source, n11, n13, controls, lower))
    for path, digest in producer["input_sha256"].items():
        assert sha(ROOT / path) == digest
    assert sum(item["raw_target_weight_columns"] for item in n11["entries"]) == 186679
    assert sum(item["raw_target_weight_columns"] for item in n13["entries"]) == 24484
    assert all(item["all_rows_zero"] for item in (*n11["entries"], *n13["entries"]))
    assert [len(item["radical_word"]) for item in controls["controls"]] == [11, 13]
    assert all(Fraction(item["exact_unrestricted_row"][0]) != 0 for item in controls["controls"])
    assert lower["N9_raw_target_weight_columns_each_row"] == 477743
    raw = [0] * 38
    for entry in target["source_rows"]:
        raw[entry["source_index"]] = entry["raw_row_value"]
    branches = {}
    for branch in ("plus", "minus"):
        basis13 = [[Fraction(x) for x in vector]
                   for vector in prior_basis["branches"][branch]["remaining_source_basis"]]
        assert len(basis13) == 13 and rank(basis13) == 13
        projected = [sum(raw[i] * vector[i] for i in range(38)) for vector in basis13]
        assert rank([projected]) == 1
        assert [str(x) for x in projected] == producer["branches"][branch]["row_projection_on_selected13"]
        basis12 = [[Fraction(x) for x in vector]
                   for vector in producer["branches"][branch]["remaining_full38_source_basis"]]
        assert len(basis12) == 12 and rank(basis12) == 12
        assert all(sum(raw[i] * vector[i] for i in range(38)) == 0 for vector in basis12)
        image = [[sum(Fraction(witness["row"][i]) * vector[i] for i in range(38))
                  for vector in basis12]
                 for witness in source["branches"][branch]["image_witnesses"]]
        assert rank(image) == 3
        branches[branch] = {"prior_selected_source_dimension": 13,
                            "literal_h14_row_rank": 1,
                            "selected_source_dimension_after": 12,
                            "nonnull_fhat_image_rank_after": 3}
    report = {"schema": "p06-grade10-h14-first-row-necessary-independent-v1",
              "passed": True, "branches": branches,
              "new_full_raw_weight_correction_counts": {"N11": 186679, "N13": 24484},
              "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
              "scope": "Exact correction-clean necessary h14 literal row2452 to1641 on the prior selected13D grade-ten source family. Independent full17 target, complete N13+sN11 raw type768 zeros with unrestricted controls, and inherited same-row lower N9/N7/N5/N3/N1 zeros give 13-to12 in both branches. Normalized-nonnull image remains rank three. Further h14 rows and full selector remain open."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
