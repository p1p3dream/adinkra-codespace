#!/usr/bin/env python3
"""Inventory nonnegative homogeneous regular-G4 even grades after grade ten."""

import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRESENTATION = BASE / "actual-image-curvature-fourform-koszul-finite-presentation.json"
PRESENTATION_AUDIT = BASE / "actual-image-curvature-fourform-regular-koszul-rank-independent-audit.json"
OUT = BASE / "actual-image-curvature-fourform-homogeneous-even-grade-status-v1.json"
NOTES = {
    10: ("nonnull_image_excluded_common_parameter", "actual-image-curvature-fourform-grade10-complete-ambient-nonnull-image-exclusion-20261101.md"),
    12: ("selected_source_zero_common_parameter", "actual-image-curvature-fourform-grade12-complete-ambient-selector-obstruction-20261101.md"),
    14: ("selected_source_zero_common_parameter", "actual-image-curvature-fourform-grade14-complete-selector-20261031.md"),
    16: ("selected_source_zero_common_parameter", "actual-image-curvature-fourform-grade16-first-heights-20261031.md"),
    18: ("selected_source_zero_common_parameter", "actual-image-curvature-fourform-grade18-complete-ambient-selector-obstruction-20261031.md"),
    20: ("selected_source_zero_common_parameter", "actual-image-curvature-fourform-grade20-regular-g4-selector-no-go-20261031.md"),
    22: ("selected_source_zero_common_parameter", "actual-image-curvature-fourform-grade22-regular-g4-selector-no-go-20261031.md"),
    24: ("strict_regular_source_zero", "actual-image-curvature-fourform-grade24-26-regular-source-closure-20261031.md"),
    26: ("strict_regular_source_zero", "actual-image-curvature-fourform-grade24-26-regular-source-closure-20261031.md"),
    28: ("strict_regular_source_zero", "actual-image-curvature-fourform-grade28-regular-g4-source-no-go-20261031.md"),
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    presentation = json.loads(PRESENTATION.read_text())
    audit = json.loads(PRESENTATION_AUDIT.read_text())
    assert presentation["passed"] and audit["passed"]
    assert presentation["regular_G4_module_rank"] == 154
    primitive = presentation["regular_G4_primitive_by_theta_and_momentum"]
    assert sum(row["multiplicity"] for row in primitive) == 154
    paths = [PRESENTATION, PRESENTATION_AUDIT]
    grades = []
    for grade in range(0, 31, 2):
        primitive_count = total = 0
        by_theta = {}
        for row in primitive:
            theta, momentum, multiplicity = row["theta"], row["momentum_degree"], row["multiplicity"]
            difference = theta - 2 * momentum - grade
            if difference < 0 or difference % 4:
                continue
            total += multiplicity
            if difference == 0:
                primitive_count += multiplicity
            by_theta[str(theta)] = by_theta.get(str(theta), 0) + multiplicity
        status, note = NOTES.get(grade, ("unclosed", None))
        if total == 0:
            status = "no_source_by_presentation"
        item = {"grade": grade, "complete_regular_descending_hom_dimension": total,
                "primitive_generator_count_at_grade": primitive_count,
                "s_dressed_generator_count": total - primitive_count,
                "theta_level_counts": by_theta, "status": status}
        if note is not None:
            path = BASE / note
            assert path.exists()
            item["scoped_note"] = str(path.relative_to(ROOT))
            item["scoped_note_sha256"] = sha(path)
            paths.append(path)
        grades.append(item)
    expected = [77, 72, 65, 56, 47, 38, 29, 20, 13, 8, 6, 4, 3, 2, 1, 0]
    assert [item["complete_regular_descending_hom_dimension"] for item in grades] == expected
    assert grades[4]["primitive_generator_count_at_grade"] == 18
    assert grades[4]["s_dressed_generator_count"] == 29
    report = {
        "schema": "p06-homogeneous-even-grade-status-v1",
        "passed": True,
        "grades": grades,
        "smallest_nonnegative_unclosed_even_grade": 0,
        "adjacent_next_unclosed_even_grade_below_ten": 8,
        "grade_eight_complete_regular_descending_hom_dimension": 47,
        "grade_eight_new_primitive_channels": 18,
        "grade_eight_s_dressed_grade_twelve_channels": 29,
        "nonnegative_even_grades_at_or_above_thirty_regular_descending_dimension": 0,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in dict.fromkeys(paths)},
        "scope": "Planning inventory for the single four-form parent and scalar-superfield target, restricted to nonnegative homogeneous even grades in the strict polynomial regular-G4 source category. Grade closure statuses inherit only the linked scoped common-parameter selector or strict-source notes. The free Q[s] module also has negative grades by further s dressing, so this is not a universal finite-grade stopping theorem. Mixed grades, image-only descent, changed parents and off-shell existence are separate.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
