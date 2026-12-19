#!/usr/bin/env python3
"""Independent preadjoint W/action support test for omitted j6 nuisances."""
from __future__ import annotations

from collections import defaultdict
import hashlib
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
OUT = BASE / "theta12_j6_missing_family_support_independent_v1.json"
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as source  # noqa: E402
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as physical  # noqa: E402


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def contraction(form_type, branch, w_type, covectors, w, inverse_action):
    """Contract W and gamma first, before any highest-vector or target mask."""
    form_map = source.form_adapter(form_type, branch)
    terms = defaultdict(lambda: [0, 0])
    for copy, sign in covectors:
        for flat, wr, wi in w[w_type]["covector_rows"][copy]:
            a, alpha = divmod(flat, 32)
            for beta in range(32):
                for form, ar, ai in inverse_action[a, alpha, beta]:
                    z_re, z_im = wr * ar - wi * ai, wr * ai + wi * ar
                    for exterior, er, ei in form_map.get(form, ()):
                        x = terms[beta, exterior]
                        x[0] += sign * (er * z_re - ei * z_im)
                        x[1] += sign * (er * z_im + ei * z_re)
    return {key: tuple(value) for key, value in terms.items() if any(value)}


def main() -> None:
    assert not OUT.exists()
    producer_path = BASE / "theta12_j6_missing_family_support_v1.json"
    producer = json.loads(producer_path.read_text())
    assert producer["passed"] and producer["omitted_unique_highest_columns"]["total"] == 237
    spinor, inverse_spinor = source.source_maps()
    _, inverse_action = physical.probe.actions()
    w_path = physical.W
    w = json.loads(w_path.read_text())["highest_covectors"]
    specs = {
        6: [("16", [(0, 1)]), ("16", [(2, 1)]), ("128", [(1, 1)])],
        7: [("16", [(1, 1)]), ("16", [(3, 1)]), ("128", [(0, 1)])],
        8: [("16", [(0, 1), (2, -1)])],
    }
    cases = [(7, 6, "84", branch) for branch in ("84p", "84n")]
    cases += [(7, 7, "84", branch) for branch in ("84p", "84n")]
    cases += [(8, 7, branch, branch) for branch in ("36", "126")]
    cases += [(8, 8, branch, branch) for branch in ("36", "126")]
    cases += [(9, 8, form, branch) for form, branch in
              (("36", "36"), ("84", "84p"), ("84", "84n"), ("126", "126"))]
    assert len(cases) == 12
    report = []
    for degree, target_grade, form, branch in cases:
        required_factor = 0 if degree == target_grade + 1 else 1
        assert degree in (target_grade, target_grade + 1)
        sectors = []
        for w_type, covectors in specs[target_grade]:
            terms = contraction(form, branch, w_type, covectors, w, inverse_action)
            required = {key: value for key, value in terms.items()
                        if inverse_spinor[key[0]][0] == required_factor}
            assert not required
            sectors.append({"w_type": w_type, "covectors": covectors,
                            "all_spinor_factor_cells": len(terms),
                            "source_required_factor_cells": len(required)})
        report.append({"source_degree": degree, "target_degree": target_grade,
                       "branch": branch, "required_spinor_factor": required_factor,
                       "w_sectors": sectors})
    mutations = []
    for degree, target_grade, form, branch, copy, expected in (
        (7, 6, "84", "84n", 1, 26),
        (8, 8, "36", "36", 1, 14),
        (9, 8, "84", "84n", 1, 26),
    ):
        required_factor = 0 if degree == target_grade + 1 else 1
        altered = contraction(form, branch, "16", [(copy, 1)], w, inverse_action)
        required = [(beta, exterior, value) for (beta, exterior), value in altered.items()
                    if inverse_spinor[beta][0] == required_factor]
        assert len(required) == expected
        mutations.append({"source_degree": degree, "target_degree": target_grade,
                          "branch": branch, "replacement_w_copy": copy,
                          "nonzero_required_factor_cells": len(required),
                          "first_nonzero": [required[0][0], required[0][1],
                                            list(required[0][2])]})
    # Independent representation count for each selected target grouping.
    pair_hashes = {}
    for target_grade in (6, 7, 8):
        exterior_grade = 11 - target_grade
        total = 0
        for typ, covectors in specs[target_grade]:
            path = BASE / f"theta11_pair_j{exterior_grade}_{typ}.json"
            pair = json.loads(path.read_text())
            assert pair["passed"]
            total += len(pair["exterior_pivot_rows"])
            pair_hashes[str(path.relative_to(ROOT))] = sha(path)
        # j6 has two W16 copies plus W128, j7 likewise, j8 a combined W16.
        assert total == {6: 113, 7: 89, 8: 12}[target_grade]
    result = {
        "schema": "strict330-j6-missing-family-support-independent-v1",
        "passed": True,
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in
                         (producer_path, w_path, physical.PHASE)},
        "target_pair_sha256": pair_hashes,
        "omitted_unique_source_columns": 237,
        "structural_zero_cases": report,
        "w_copy_mutation_positive_controls": mutations,
        "scope": "Independent W/Gamma/form contraction before highest projection. Each of "
                 "the twelve omitted correction cases has zero coefficient in the spinor "
                 "factor required by its source and target radical degrees. Positive "
                 "W-copy mutations expose nonzero required-factor coefficients. This "
                 "certifies zero on the selected j6/j7/j8 sectors only; it does not by "
                 "itself prove earlier-row compatibility or full first-lift closure.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
