#!/usr/bin/env python3
"""Static scope inventory for the output-filtering PBW helper."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = ROOT / "scripts/offshell11"
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-charge-six-helper-scope-audit-v1.json"

HELPER = "p06_grade24_h3_right_q_type768_probe.py"
FULL_SCANS = {
    "p06_grade10_h12_a_only_global_target_v1.py",
    "p06_grade14_h6_geometric_global_identity.py",
    "p06_grade14_h8_four_geometric_global_rank.py",
}
DERIVED_GLOBAL = "p06_grade14_h8_global_raw_rank3.py"
MANUAL_FULL_SCANS = {
    "p06_grade14_h6_global_identity_independent_audit.py",
    "p06_grade14_h8_four_geometric_global_independent_audit.py",
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    helper = (SCRIPTS / HELPER).read_text()
    assert "if abs(old.charge(output_state)) != 6:" in helper
    calls = {}
    for path in sorted(SCRIPTS.glob("p06_*.py")):
        if path.name == Path(__file__).name:
            continue
        lines = path.read_text().splitlines()
        numbers = [i + 1 for i, line in enumerate(lines) if "left_f_after_t(" in line]
        if numbers:
            calls[path.name] = numbers
    assert len(calls) == 49
    assert FULL_SCANS <= calls.keys()
    assert DERIVED_GLOBAL in calls and HELPER in calls
    literal = sorted(set(calls) - FULL_SCANS - {DERIVED_GLOBAL, HELPER})
    assert len(literal) == 44
    for name in MANUAL_FULL_SCANS:
        text = (SCRIPTS / name).read_text()
        assert "abs(fock.charge(target))" in text and ("!= 6" in text or "!=6" in text)
    grade14_h6 = BASE / "actual-image-curvature-fourform-grade14-h6-full-pbw-countercanary-independent-v1.json"
    grade10_h12 = BASE / "actual-image-curvature-fourform-grade10-h12-a-line-full-pbw-countercanary-independent-v1.json"
    h8_four = BASE / "actual-image-curvature-fourform-grade14-h8-four-geometric-global-rank.json"
    h8_three = BASE / "actual-image-curvature-fourform-grade14-h8-global-raw-rank3.json"
    h8_gate = BASE / "actual-image-curvature-fourform-grade14-h8-three-row-necessary-independent-audit.json"
    h6_gate = BASE / "actual-image-curvature-fourform-grade14-h6-three-row-necessary-independent-audit.json"
    q5_h1 = BASE / "actual-image-curvature-fourform-grade12-q5-h1-selector-gate.json"
    report = {
        "schema": "p06-charge-six-helper-scope-audit-v1",
        "passed": True,
        "helper": HELPER,
        "helper_output_filter": "abs(charge(output_state)) == 6",
        "direct_callsite_count": len(calls),
        "direct_callsites_with_lines": calls,
        "class_table": [
            {"class": "helper definition and its self-check", "count": 1, "files": [HELPER]},
            {"class": "all-65536-input scan, but charge-six output only", "count": 3,
             "files": sorted(FULL_SCANS)},
            {"class": "global-rank binder built on projected scan plus literal rows", "count": 1,
             "files": [DERIVED_GLOBAL]},
            {"class": "literal selected rows, probes, or controls; no full-output upper bound", "count": 44,
             "files": literal},
            {"class": "manual PBW all-input scans with the same charge-six filter", "count": 2,
             "files": sorted(MANUAL_FULL_SCANS)},
        ],
        "affected_claims": [
            "Grade14 h6 geometric all-input full-Fhat identity is false. The charge-six projected identity remains true.",
            "Grade10 h12 A-line all-input full-Fhat identity is false. The charge-six projected identity remains true.",
            "Grade14 h8 four-geometric rank2 and five-source rank3 are exact only for the charge-six projected target. Full-Fhat image rank upper bounds are not established by those scans.",
        ],
        "retained_claims": [
            "Every already computed literal charge-six row value remains valid because the output filter retains that row.",
            "Grade14 h6 and h8 correction-clean selected-row necessary reductions depend on selected minors and ambient correction zeros, not on full-output image upper bounds.",
            "Grade12 q5 h1 and grade18/20 selected-row diagnostics do not infer a full-output upper rank from the helper.",
            "Grade10 h8 inherited selected rows use literal charge-six values, not the false grade14 h6 all-output identity.",
        ],
        "bindings": {str(path.relative_to(ROOT)): sha(path) for path in
                     (SCRIPTS / HELPER, grade14_h6, grade10_h12,
                      h8_four, h8_three, h8_gate, h6_gate, q5_h1)},
    }
    assert not OUT.exists()
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
