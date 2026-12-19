#!/usr/bin/env python3
"""Reconcile grade-eight and repaired grade-ten source exclusions."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PREVIOUS = BASE / "actual-image-curvature-fourform-homogeneous-even-grade-status-v3.json"
GRADE8 = BASE / "actual-image-curvature-fourform-grade8-recorded47-exclusion-20261101.md"
GRADE8_BINDER = BASE / "actual-image-curvature-fourform-grade8-recorded47-strict-family-exclusion-binder-v1.json"
GRADE8_AUDIT = BASE / "actual-image-curvature-fourform-grade8-recorded47-final-independent-audit-v1.json"
GRADE10 = BASE / "actual-image-curvature-fourform-grade10-corrected-complete-source-zero-20261101.md"
GRADE10_AUDIT = BASE / "actual-image-curvature-fourform-grade10-corrected-complete-source-zero-final-independent-v1.json"
GRADE10_IMAGE = BASE / "actual-image-curvature-fourform-grade10-full38-allcharge-image-injectivity-20261101.md"
GRADE10_IMAGE_AUDIT = BASE / "actual-image-curvature-fourform-grade10-full38-allcharge-global-rank-independent-v1.json"
RETRACTION = BASE / "actual-image-curvature-fourform-grade10-h6-one-rotor-dependency-supersession-v1.json"
PRESENTATION = BASE / "actual-image-curvature-fourform-koszul-finite-presentation.json"
PRESENTATION_AUDIT = BASE / "actual-image-curvature-fourform-regular-koszul-rank-independent-audit.json"
OUT = BASE / "actual-image-curvature-fourform-homogeneous-even-grade-status-v4.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    report = json.loads(PREVIOUS.read_text())
    assert report["passed"] and len(report["grades"]) == 16
    assert [item["grade"] for item in report["grades"]] == list(range(0, 31, 2))
    grade8 = report["grades"][4]
    grade10 = report["grades"][5]
    assert grade8["complete_regular_descending_hom_dimension"] == 47
    assert grade10["complete_regular_descending_hom_dimension"] == 38
    assert json.loads(GRADE8_BINDER.read_text())["finite_model_nonzero_coefficient_kernel_excluded"]
    assert json.loads(GRADE8_AUDIT.read_text())["passed"]
    assert json.loads(GRADE10_AUDIT.read_text())["passed"]
    assert json.loads(GRADE10_IMAGE_AUDIT.read_text())["passed"]
    assert json.loads(RETRACTION.read_text())["passed"]

    grade8["status"] = "selected_source_zero_common_parameter"
    grade8["scoped_note"] = str(GRADE8.relative_to(ROOT))
    grade8["scoped_note_sha256"] = sha(GRADE8)
    grade8["selected_source_dimension_after_necessary_gates"] = 0
    grade10["status"] = "selected_source_zero_common_parameter_repaired_chain"
    grade10["scoped_note"] = str(GRADE10.relative_to(ROOT))
    grade10["scoped_note_sha256"] = sha(GRADE10)
    grade10.pop("selected_source_dimension_after_necessary_gates", None)
    grade10.pop("allcharge_fhat_rank_on_selected_kernel", None)
    grade10["full_source_allcharge_fhat_rank"] = 38
    grade10["selected_source_dimension_after_necessary_gates"] = 0

    report["schema"] = "p06-homogeneous-even-grade-status-v4"
    report["adjacent_next_unclosed_even_grade_below_ten"] = 6
    report["smallest_nonnegative_unclosed_even_grade"] = 0
    report["supersedes_sha256"] = sha(PREVIOUS)
    report["scope_retraction_sha256"] = sha(RETRACTION)
    report["scope_correction"] = (
        "Grades8 and 10 each have zero selected source in their respective complete recorded "
        "homogeneous strict regular-G4 families at normalized nonnull momentum. Grade10's "
        "old selected8/2 chain remains retracted after a one-rotor dual error, but a separately "
        "repaired two-rotor chain reaches source dimension zero. The complete 38-source "
        "all-charge Fhat map is independently injective."
    )
    report.pop("allcharge_rank_independent_sha256", None)
    report["grade10_full_source_allcharge_rank_independent_sha256"] = sha(GRADE10_IMAGE_AUDIT)
    report["input_sha256"] = {
        str(path.relative_to(ROOT)): sha(path)
        for path in (PREVIOUS, PRESENTATION, PRESENTATION_AUDIT, GRADE8, GRADE8_BINDER,
                     GRADE8_AUDIT, GRADE10, GRADE10_AUDIT, GRADE10_IMAGE,
                     GRADE10_IMAGE_AUDIT, RETRACTION, Path(__file__))
    }
    report["scope"] = (
        "Planning inventory for the single four-form parent and scalar-superfield target, "
        "restricted to nonnegative homogeneous even grades in the strict polynomial regular-G4 "
        "source category. Grade statuses inherit only their linked scoped evidence. Negative "
        "grades remain in the free Q[s] module, so this is not a universal finite stopping theorem. "
        "Mixed grades, image-only descent, changed parents and off-shell existence are separate."
    )
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), grade8["status"], grade10["status"])


if __name__ == "__main__":
    main()
