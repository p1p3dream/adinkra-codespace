#!/usr/bin/env python3
"""Independent corrected 26-row W320 quartic image witness."""
from __future__ import annotations

import gzip
import hashlib
import itertools
import json
from pathlib import Path

import direct_splitting_fourform330_d1_320_theta4_independent_audit as legacy
from p06_grade14_h6_three_row_necessary_independent_audit import determinant, rank

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRIMARY = BASE / "theta4_image.json"
OUT = BASE / "theta4_corrected_compact_independent_audit.json"
J_SIGNS = (1, -1, 1, -1, -1, 1, -1, 1, 1, -1, 1, -1, -1, 1, -1, 1)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p = json.loads(PRIMARY.read_text())
    highest = json.loads(legacy.HIGHEST.read_text())
    with gzip.open(legacy.PAYLOAD, "rt") as handle:
        payload = json.load(handle)["modules"]
    g, c, gamma, eta, dual = legacy.frame()
    old_spin = legacy.spinor_transport(g, c)
    spin = [[(old_spin[factor][15 - i][0],
              old_spin[factor][15 - i][1] * J_SIGNS[15 - i]) for i in range(16)]
            for factor in range(2)]
    U = legacy.u_matrices(gamma, c, eta)
    selected = p["compact_rank_witness"]["rows"]
    columns = []
    supports = []
    for branch in ("36", "84p", "84n", "126"):
        label = "84" if branch.startswith("84") else branch
        degree = {"36": 2, "84": 3, "126": 4}[label]
        external = list(itertools.combinations(range(9), degree))
        pairings = legacy.coeval(degree)
        physical = {ex: legacy.ext_physical(ex, branch) for ex in external}
        for index in range(highest["multiplicities"][label]):
            records = [row[index] for row in payload[label]]
            source = legacy.make_source(records, external, pairings, physical, spin)
            supports.append(len(source))
            columns.append(legacy.selected_rows(source, selected, U, dual, eta))
    assert len(columns) == 30 and supports == p["source_support"]
    defects = legacy.defect_rows(selected, g, c, gamma, eta, dual, U)
    selected_source_rank = rank(list(map(list, zip(*columns))))
    selected_augmented_rank = rank(list(map(list, zip(*(columns + defects)))))
    assert selected_source_rank == 25 and selected_augmented_rank == 26
    chosen = p["compact_rank_witness"]["columns"]
    minor = [[(columns + defects)[j][i] for j in chosen] for i in range(len(selected))]
    exact = determinant(minor)
    assert str(exact) == p["compact_rank_witness"]["exact_determinant"]
    assert exact % 65521 == p["compact_rank_witness"]["determinant_mod_65521"]
    assert selected_source_rank <= 28
    separator = p["compact_dual_source_separator"]
    assert len(separator) == len(selected) == 26
    assert all(sum(weight * value for weight, value in zip(separator, column)) == 0
               for column in columns)
    defect_values = [sum(weight * value for weight, value in zip(separator, defect))
                     for defect in defects]
    assert defect_values == p["defect_obstruction_values"] == [-133056, -399168]
    assert defect_values == [-63 * value for value in p["leading_scalar_values"]]
    report = {
        "schema": "strict-fourform330-w320-theta4-corrected-compact-independent-audit-v1",
        "passed": True,
        "source_lie_variance_bound_separately": "spinor_variance_independent_audit.json",
        "corrected_26_row_source_rank": selected_source_rank,
        "corrected_26_row_augmented_rank": selected_augmented_rank,
        "compact_exact_determinant": str(exact),
        "compact_determinant_mod_65521": exact % 65521,
        "source_supports": supports,
        "compact_left_separator": separator,
        "separator_defect_values": defect_values,
        "separator_equals_minus_63_times_leading_scalar": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (PRIMARY, legacy.HIGHEST, legacy.PAYLOAD, legacy.GAMMA, legacy.SCREEN)},
        "scope": "Independent exact 26-row lower-bound witness after primal Spin9 repair. It does not by itself prove full image rank25/26 or that a defect combination cancels on every target coordinate; those require a full sparse exact relation check.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
