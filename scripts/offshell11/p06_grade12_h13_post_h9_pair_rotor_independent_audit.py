#!/usr/bin/env python3
"""Independent source-only h13 filtered-radical audit after the h9 gate."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade12_h5_post_h13_target_independent_audit import local_options, transform
from p06_grade12_h15_h17_pair_rotor_independent_audit import P06, ROOT, source
from p06_grade12_h9_post_h5_row2452_independent_audit import residual_basis_four


PRIMARY = P06 / "actual-image-curvature-fourform-grade12-h13-post-h9-global-target-probe.json"
MANIFEST = P06 / "actual-image-curvature-fourform-grade12-h13-thirteen-formal-source-manifest.json"
H9 = P06 / "actual-image-curvature-fourform-grade12-h9-post-h5-necessary-reduction-independent-audit.json"
OPTIONS = P06 / "actual-image-curvature-fourform-grade12-h7-source-inverse-options.bin"
OUT = P06 / "actual-image-curvature-fourform-grade12-h13-post-h9-pair-rotor-independent-audit.json"
ACTIVE = (
    "q1-theta14-00100", "q1-theta14-00100-extra",
    "q3-theta18-00100", "q3-theta18-00100-extra",
    "q5-theta22-00100", "q7-theta26-00100",
)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    primary = json.loads(PRIMARY.read_text())
    manifest = json.loads(MANIFEST.read_text())
    h9 = json.loads(H9.read_text())
    assert primary["passed"] and manifest["passed"] and h9["passed"]
    entries = {entry["name"]: entry for entry in manifest["entries"]}
    assert len(entries) == 13 and set(ACTIVE) <= set(entries)
    basis = residual_basis_four()
    omitted = sorted(set(entries)-set(ACTIVE))
    branches = {}
    for branch in ("plus", "minus"):
        names, four = basis[branch]
        row = [int(value) for value in h9["post_h5_h9_target_row"][branch]]
        assert row[0] == row[2] == 0 and row[1] != 0
        factor = -row[1]//row[3]
        assert -row[1] == factor*row[3]
        assert factor == (9 if branch == "plus" else 1)
        generators = (four[0], four[2], [a+factor*b for a, b in zip(four[1], four[3])])
        assert len(generators) == 3
        assert all(all(vector[names.index(name)] == 0 for name in omitted)
                   for vector in generators)
        branches[branch] = {"post_h9_basis_dimension": 3,
                            "h9_kernel_generator_factor": factor,
                            "all_seven_omitted_hook_coordinates_zero": True,
                            "active_coordinate_rows": [
                                [vector[names.index(name)] for name in ACTIVE]
                                for vector in generators]}
    options = local_options(OPTIONS)
    reports = []
    for name in ACTIVE:
        entry = entries[name]
        path = ROOT / entry["formal_payload"]
        assert sha(path) == entry["formal_payload_sha256"]
        formal = source(path)
        degree = entry["radical_degree"]
        split, stats = transform(formal, options, degree)
        assert not split
        lower, lower_stats = transform(formal, options, degree-2)
        assert lower
        reports.append({"name": name, "formal_support": len(formal),
                        "h13_radical_degree": degree,
                        "h13_split_support": len(split),
                        "lower_radical_degree": degree-2,
                        "lower_split_support": len(lower),
                        "pair_groups": stats["pair_groups"]})
        print(name, degree, len(split), degree-2, len(lower), flush=True)
    receipt = {
        "schema": "p06-grade12-h13-post-h9-pair-rotor-independent-audit-v1",
        "passed": True,
        "branches": branches,
        "active_source_reports": reports,
        "all_13_source_coordinates_accounted_for": True,
        "all_active_h13_split_jets_zero_before_right_Q_and_Fhat": True,
        "nonzero_lower_N_controls": len(reports),
        "scope": "Independent source-only proof that all six post-h9-active h13 source jets vanish at their selected radical degree and seven omitted hook coordinates vanish on the residual three-plane. Lower-radical positive controls show the rotor is nontrivial. No ambient h12 correction or selector inference.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (PRIMARY, MANIFEST, H9, OPTIONS,
                          *(ROOT / entries[name]["formal_payload"] for name in ACTIVE))},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
