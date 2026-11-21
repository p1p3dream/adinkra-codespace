#!/usr/bin/env python3
"""Exact hook429 coefficient freedom in the saved P04 old-old/gauge affine system."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import p04_aux_all11_gauge_separator_screen as extra
import p04_aux_mixed_gauge_linear_screen as six
from verify_p04_first_slice_rank import rref

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "new_fermion1408_old_affine_hook_gate.json"


def main():
    solution_path = BASE / "all11_gauge_solution.json"
    solution = json.loads(solution_path.read_text())
    raw = json.loads(six.FROZEN.read_text())
    gauge = [[Fraction(x) for group in raw["groups"] for x in group[field]]
             for field in ("gauge_left_coordinates", "gauge_right_coordinates")]
    cols = list(gauge)
    blocks = {}
    for name, rel in six.FILES + [(name, rel) for name, _, rel in extra.FILES]:
        data = json.loads((ROOT / rel).read_text())
        start = len(cols)
        cols.extend([[Fraction(x) for group in data["groups"]
                      for x in group["candidate_coordinates"][q]]
                     for q in range(data["candidate_compositions"])])
        blocks[name] = [start, len(cols)]
    assert len(cols) == 114
    hook_indices = list(range(*blocks["hook2"]))
    assert len(hook_indices) == 4
    rows = [[col[i] for col in cols] for i in range(37)]
    for selected in solution["selected_independent_row_indices"]:
        if selected < 37:
            continue
        alpha, beta, eps, u, spin = solution["first_534_unsym_descriptors"][selected - 37]
        row = six.candidate_row(alpha, beta, eps, u, spin)
        for name, rank, _ in extra.FILES:
            row.extend(extra.form_values(rank, alpha, beta, eps, u, spin)
                       if name.startswith("form") else
                       extra.hook_values(rank, alpha, beta, eps, u, spin))
        assert len(row) == len(cols)
        rows.append([Fraction(x) for x in row])
    assert len(rows) == 46
    reduced, pivots = rref(rows, len(cols))
    assert len(pivots) == solution["exact_joint_rank"] == 46
    free = [j for j in range(len(cols)) if j not in pivots]
    projected = []
    for j in free:
        vector = [Fraction(0)] * len(cols)
        vector[j] = 1
        for i, pivot in enumerate(pivots):
            vector[pivot] = -reduced[i][j]
        projected.append([vector[k] for k in hook_indices])
    hook_reduced, hook_pivots = rref(projected, 4)
    hook_variation_rank = len(hook_pivots)
    assert hook_variation_rank <= 4
    result = {
        "passed": True,
        "selected_affine_equations": len(rows),
        "selected_affine_rank": len(pivots),
        "candidate_columns": len(cols),
        "homogeneous_nullity": len(free),
        "hook429_coefficient_column_indices": hook_indices,
        "hook429_variation_rank_in_selected_affine_kernel": hook_variation_rank,
        "hook429_variation_basis": [[str(x) for x in row]
                                      for row in hook_reduced[:hook_variation_rank]],
        "scope": "Exact projection of the saved 37 old-old plus 9 selected unsym gauge equations, not the complete all-charge gauge cycle. Any apparent hook freedom is only a necessary affine preflight until full gauge and factorization are checked.",
        "input_sha256": {
            str(solution_path.relative_to(ROOT)): hashlib.sha256(solution_path.read_bytes()).hexdigest()
        },
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(hook_variation_rank, result["hook429_variation_basis"])


if __name__ == "__main__":
    main()
