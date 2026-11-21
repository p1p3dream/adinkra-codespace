#!/usr/bin/env python3
"""Independent rational h5 rank after grade12 h1/h3 necessary gates."""
from __future__ import annotations

import hashlib
import itertools
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = P06 / "actual-image-curvature-fourform-grade12-h5-three-row-necessary-reduction.json"
FULL = P06 / "actual-image-curvature-fourform-grade12-full29-stream-rank.json"
H3_TARGET = P06 / "actual-image-curvature-fourform-grade12-h3-hook-target-independent-audit.json"
H5_TARGET = P06 / "actual-image-curvature-fourform-grade12-h5-target-independent-audit.json"
H5_JETS = P06 / "actual-image-curvature-fourform-grade12-h5-jets-sample-independent-audit.json"
Q3_SOURCE = P06 / "actual-image-curvature-fourform-grade12-q3-theta18-20100-independent-audit.json"
N4 = [P06 / f"actual-image-curvature-fourform-grade16-h5-n4-indexed-row{i}.json"
      for i in (1, 2, 3)]
N4_AUDIT = P06 / "actual-image-curvature-fourform-grade16-h5-complete-independent-audit.json"
N2 = P06 / "actual-image-selector-n2-weight-row-shortcut.json"
N2_3 = P06 / "actual-image-curvature-fourform-grade16-h5-27031-n2-independent-audit.json"
N0 = P06 / "actual-image-curvature-fourform-grade16-h5-n0-correction-rows.json"
OUT = P06 / "actual-image-curvature-fourform-grade12-h5-necessary-independent-audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rref(rows):
    a = [[Fraction(value) for value in row] for row in rows]
    ncols = len(a[0])
    pivots = []
    for col in range(ncols):
        pivot = next((i for i in range(len(pivots), len(a)) if a[i][col]), None)
        if pivot is None:
            continue
        i = len(pivots)
        a[i], a[pivot] = a[pivot], a[i]
        factor = a[i][col]
        a[i] = [v / factor for v in a[i]]
        for j in range(len(a)):
            if j != i and a[j][col]:
                factor = a[j][col]
                a[j] = [v - factor * p for v, p in zip(a[j], a[i])]
        pivots.append(col)
        if len(pivots) == len(a):
            break
    return a, pivots


def nullspace(rows):
    a, pivots = rref(rows)
    free = [j for j in range(len(a[0])) if j not in pivots]
    vectors = []
    for j in free:
        v = [Fraction(0)] * len(a[0])
        v[j] = Fraction(1)
        for i, pivot in enumerate(pivots):
            v[pivot] = -a[i][j]
        vectors.append(v)
    return vectors


def det3(rows):
    (a, b, c), (d, e, f), (g, h, i) = rows
    return a * (e*i-f*h) - b * (d*i-f*g) + c * (d*h-e*g)


def main():
    paths = [PRIMARY, FULL, H3_TARGET, H5_TARGET, H5_JETS, Q3_SOURCE,
             *N4, N4_AUDIT, N2, N2_3, N0]
    data = {p: json.loads(p.read_text()) for p in paths}
    assert all(x["passed"] for x in data.values())
    assert [item["D5_support"] for item in data[Q3_SOURCE]["copies"]] == [135558,276384,324140]
    primary, full, h3, h5 = (data[p] for p in (PRIMARY, FULL, H3_TARGET, H5_TARGET))
    source_order = [item["name"] for item in json.loads(
        (P06 / "actual-image-curvature-fourform-grade12-h5-seven-source-manifest.json").read_text())["entries"]]
    h5_raw = [[row["source_values"][name] for name in source_order] for row in h5["rows"]]
    assert len(h5_raw) == 3
    raw_minor = det3([row[:3] for row in h5_raw])
    assert raw_minor == primary["raw_seven_source_first_three_column_minor"]
    correction = {}
    for index, n4_path in enumerate(N4):
        receipt = data[n4_path]
        assert receipt["full_raw_target_weight_basis_zero"]
        rows = [e for e in receipt["entries"] if "sector" in e]
        assert len(rows) == 4
        assert sum(e["target_weight_columns_scanned_until_first_hit"] for e in rows) == 78436
        assert all(e["first_nonzero_raw_weight_basis"] is None for e in rows)
        assert all([e["unit_input"], e["unit_output"]] ==
                   [[54817,26898],[5864,27070],[27031,5739]][index] for e in rows)
        correction[str(index+1)] = {"N4_raw_columns_zero": 78436,
                                    "sN2_raw_columns_zero": 5138,
                                    "s2N0_highest_lines_zero": 2}
    assert data[N4_AUDIT]["passed"] and data[N2]["passed"] and data[N2_3]["passed"]
    for inp, out in ((54817,26898),(5864,27070)):
        entries = [e for e in data[N2]["entries"] if e.get("unit_input") == inp and "sector" in e]
        assert len(entries) == 4 and sum(e["target_weight_columns_scanned_until_first_hit"] for e in entries) == 5138
        assert all(e["first_nonzero_raw_weight_basis"] is None and e["unit_output"] == out
                   for e in entries)
    assert len(data[N2_3]["entries"]) == 4
    assert sum(e["raw_target_weight_columns"] for e in data[N2_3]["entries"]) == 5138
    assert all(e["all_rows_zero"] for e in data[N2_3]["entries"])
    for row, pair in zip(data[N0]["rows"], ((54817,26898),(5864,27070),(27031,5739))):
        assert row["unit_input_output"] == list(pair)
        assert all(item["Fhat_row"] == ["0", "0"] for item in row["sectors"])

    names = full["ordered_columns"]
    results = {}
    for branch in ("plus", "minus"):
        kernel = full["branches"][branch]["C_integer_kernel_basis"]
        residual_h1 = [v for v in kernel if v[-3:] == [0, 0, 0]]
        assert len(residual_h1) == 23
        h3_matrix = [[sum(row["source_values"][name] * residual_h1[k][names.index(name)]
                          for name in row["source_values"]) for k in range(23)]
                     for row in h3["rows"]]
        h3_coefficients = nullspace(h3_matrix)
        assert len(h3_coefficients) == 19
        residual_h3 = [[sum(h3_coefficients[j][k] * residual_h1[k][i]
                            for k in range(23)) for i in range(29)]
                       for j in range(19)]
        h5_matrix = [[sum(row["source_values"][name] * residual_h3[k][names.index(name)]
                          for name in row["source_values"]) for k in range(19)]
                     for row in h5["rows"]]
        _, pivots = rref(h5_matrix)
        assert len(pivots) == 3
        minor = det3([[row[j] for j in pivots] for row in h5_matrix])
        assert minor != 0
        results[branch] = {"h3_residual_dimension": 19,
                           "h5_rank": 3,
                           "necessary_dimension_after_h5": 16,
                           "independent_basis_pivots": pivots,
                           "independent_basis_minor": str(minor)}
    report = {"schema": "p06-grade12-h5-necessary-independent-audit-v1", "passed": True,
              "raw_first_three_source_minor": raw_minor,
              "reused_complete_h4_correction": correction,
              "branches": results,
              "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
              "scope": "Independent rational h5 19-to-16 necessary reduction on common physical84 A'. All four q3 source contributions to each of three selected target rows are computed directly from independently reconstructed positive-D5 formal sources, and all three archived 20100 D5/cyclic payloads were checked all-mask. N4/sN2/s²N0 correction zero reuses complete grade16 raw-weight screens at identical Fhat rows and same intrinsic correction module. Full h5 split payload itself was sampled by independent reverse minors, not all-mask replay. Higher heights and full null selector remain open."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), raw_minor, results)


if __name__ == "__main__":
    main()
