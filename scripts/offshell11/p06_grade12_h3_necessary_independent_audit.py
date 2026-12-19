#!/usr/bin/env python3
"""Independent exact rank and ambient correction binder for grade12 h3."""
from __future__ import annotations

import hashlib
import itertools
import json
from fractions import Fraction
from pathlib import Path

import p06_selector_split_to_unit_fock_adapter as rotor_api
import p06_selector_split_to_unit_physical_adapter_audit as physical
import vector_grade14_transverse_scalar_coordinate_charge_dual as join_api
from p06_grade12_q5_h1_independent_audit import n0_ket

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = P06 / "actual-image-curvature-fourform-grade12-h3-four-row-necessary-reduction.json"
TARGET = P06 / "actual-image-curvature-fourform-grade12-h3-hook-target-independent-audit.json"
JETS = P06 / "actual-image-curvature-fourform-grade12-h3-hook-jets-independent-audit.json"
N2 = P06 / "actual-image-curvature-fourform-grade12-h3-new-rows-n2-independent-audit.json"
H1 = P06 / "actual-image-curvature-fourform-grade12-q5-h1-independent-audit.json"
FULL = P06 / "actual-image-curvature-fourform-grade12-full29-stream-rank.json"
N0 = P06 / "actual-image-selector-n0-total768-highest-physical-sources.json"
OUT = P06 / "actual-image-curvature-fourform-grade12-h3-necessary-independent-audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def det(rows):
    n = len(rows)
    if n == 1:
        return rows[0][0]
    return sum((-1) ** j * rows[0][j] * det([row[:j] + row[j+1:] for row in rows[1:]])
               for j in range(n))


def rank(matrix):
    a = [[Fraction(x) for x in row] for row in matrix]
    pivot = 0
    for col in range(len(a[0])):
        row = next((j for j in range(pivot, len(a)) if a[j][col]), None)
        if row is None:
            continue
        a[pivot], a[row] = a[row], a[pivot]
        factor = a[pivot][col]
        a[pivot] = [x / factor for x in a[pivot]]
        for j in range(pivot + 1, len(a)):
            factor = a[j][col]
            if factor:
                a[j] = [x - factor * y for x, y in zip(a[j], a[pivot])]
        pivot += 1
        if pivot == len(a):
            break
    return pivot


def main():
    primary, target, jets, n2, h1, full, n0 = [json.loads(p.read_text())
                                                for p in (PRIMARY, TARGET, JETS, N2, H1, FULL, N0)]
    assert all(x["passed"] for x in (primary, target, jets, n2, h1, full, n0))
    order = [item["name"] for item in jets["entries"]]
    target_rows = [[row["source_values"][name] for name in order] for row in target["rows"]]
    assert len(target_rows) == 4 and len(order) == 6
    raw_minor = det([row[:4] for row in target_rows])
    assert raw_minor == primary["six_source_target_four_by_four_minor_first_four_columns"]
    assert rank(target_rows) == 4
    assert len(n2["entries"]) == 8
    for inp in (46241, 32389):
        rows = [entry for entry in n2["entries"] if entry["unit_input_output"][0] == inp]
        assert len(rows) == 4 and sum(x["raw_target_weight_columns"] for x in rows) == 5138
        assert all(x["all_rows_zero"] for x in rows)
    h = rotor_api.load_h()
    _, join = join_api.read_join()
    n0_supports = {}
    for inp, out in ((54817, 26898), (6169, 5739), (46241, 45673), (32389, 28566)):
        row = next(entry for entry in target["rows"] if entry["input_output"] == [inp, out])
        reverse = dict(row["reverse_Fhat"])
        values = []
        for item in n0["entries"]:
            ket = n0_ket(item["typed_free_records"], inp, h, join)
            unit = {}
            for (a, r), pair in ket.items():
                for state, coefficient in physical.physical_basis(a, r, h).items():
                    current = unit.get(state, (Fraction(0), Fraction(0)))
                    unit[state] = (current[0] + coefficient * pair[0],
                                   current[1] + coefficient * pair[1])
            value = tuple(sum(reverse.get(state, 0) * unit[state][part] for state in unit)
                          for part in (0, 1))
            assert value == (0, 0)
            values.append({"split_ket_support": len(ket),
                           "unit_ket_support": sum(x != (0, 0) for x in unit.values()),
                           "selected_Fhat_row": [str(x) for x in value]})
        n0_supports[str(inp)] = values
    assert [row["split_ket_support"] for row in n0_supports["6169"]] == [10, 10]
    source_indices = [full["ordered_columns"].index(name) for name in order]
    branches = {}
    for branch in ("plus", "minus"):
        kernel = full["branches"][branch]["C_integer_kernel_basis"]
        assert len(kernel) == 26
        residual = [v for v in kernel if v[-3:] == [0, 0, 0]]
        assert len(residual) == 23
        matrix = [[sum(target_rows[i][j] * residual[k][source_indices[j]]
                       for j in range(6)) for k in range(23)] for i in range(4)]
        assert rank(matrix) == 4
        indices = (13, 17, 18, 20)
        minor = det([[row[k] for k in indices] for row in matrix])
        assert minor == primary["branches"][branch]["four_by_four_witness"]["determinant"]
        assert minor == -1652947840509509055283200000000000
        branches[branch] = {"h1_residual_dimension": 23, "h3_row_rank": 4,
                            "necessary_dimension_after_h3": 19,
                            "witness_basis_indices": list(indices), "witness_minor": minor}
    report = {"schema": "p06-grade12-h3-necessary-independent-audit-v1", "passed": True,
              "raw_four_source_minor": raw_minor, "ambient_sN0_split_ket_supports": n0_supports,
              "new_N2_full_raw_weight_columns_per_row": 5138,
              "branches": branches,
              "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                               for path in (PRIMARY, TARGET, JETS, N2, H1, FULL, N0)},
              "scope": "Independent exact grade12 h3 23-to-19 necessary reduction on common physical84 A': four raw target rows, two new full N2 screens, prior two N2 screens by bound receipts, and all four sN0 selected kets. Higher heights and full null selector remain open."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), raw_minor, branches)


if __name__ == "__main__":
    main()
