#!/usr/bin/env python3
"""Independent literal Fock replay of six dressed grade10 h8 raw target maps."""

import hashlib
import json
import struct
from fractions import Fraction
from pathlib import Path

from p06_grade14_h4_three_source_independent_audit import right_charge, word_action
from p06_grade14_h2_n1_weight_row_independent_audit import fhat_rows
from p06_grade10_post_h4_c_intersection_independent_audit import rank


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = P06 / "actual-image-curvature-fourform-grade10-h8-dressed-raw-rank-preflight-v1.json"
OLD = P06 / "actual-image-curvature-fourform-grade14-h6-six-source-target-rank.json"
SOURCE = P06 / "actual-image-curvature-fourform-grade10-full38-source-manifest.json"
POST = P06 / "actual-image-curvature-fourform-grade10-full38-h6-three-row-necessary-binder-v2.json"
POST_AUDIT = P06 / "actual-image-curvature-fourform-grade10-h6-final-binder-independent-audit-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade10-h8-dressed-raw-independent-audit-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def determinant(a):
    a = [[Fraction(v) for v in row] for row in a]
    result = Fraction(1)
    for j in range(len(a)):
        pivot = next((i for i in range(j, len(a)) if a[i][j]), None)
        assert pivot is not None
        if pivot != j:
            a[j], a[pivot] = a[pivot], a[j]
            result = -result
        factor = a[j][j]
        result *= factor
        for i in range(j + 1, len(a)):
            z = a[i][j] / factor
            for k in range(j + 1, len(a)):
                a[i][k] -= z * a[j][k]
    return result


def main():
    primary, old, source, post, post_audit = [json.loads(path.read_text())
        for path in (PRIMARY, OLD, SOURCE, POST, POST_AUDIT)]
    assert all(x["passed"] for x in (primary, old, source, post, post_audit))
    for name, digest in primary["input_sha256"].items():
        assert sha(ROOT / name) == digest
    selected = [tuple(row) for row in primary["selected_rows"]]
    assert selected == [(5737, 5739), (5864, 10390), (5864, 27070),
                        (5992, 5673), (54817, 26898)]
    inverse = fhat_rows({output for _, output in selected})
    right = {inp: right_charge(inp) for inp, _ in selected}
    row_values = [[0] * 6 for _ in selected]
    scales = [128, 128, 128, 32, 8, 2]
    for column, (entry, scale) in enumerate(zip(old["sources"], scales)):
        path = P06 / f"actual-image-curvature-fourform-grade14-{entry['name']}-h6-forward-numerator.bin"
        assert sha(path) == entry["numerator_sha256"]
        blob = path.read_bytes()
        assert blob[:8] == b"P06F14O1"
        n, = struct.unpack_from("<I", blob, 8)
        assert n == entry["unit_terms"] and len(blob) == 12 + 12*n
        for i in range(n):
            mask, numerator = struct.unpack_from("<Iq", blob, 12 + 12*i)
            assert numerator % scale == 0
            coefficient = numerator // scale
            for r, (inp, output) in enumerate(selected):
                wanted = inverse[output]
                for state, rr in right[inp].items():
                    step, middle = word_action(mask, state)
                    if step:
                        row_values[r][column] += coefficient * rr * step * wanted.get(middle, 0)
        print(entry["name"], n, flush=True)
    assert row_values == [r["values"] for r in old["selected_independent_rows"]]
    dressed = [[row[1], -row[0] // 8, row[2], row[3], row[4], row[5]]
               for row in row_values]
    assert all(row[0] % 8 == 0 for row in row_values)
    assert [[str(x) for x in row] for row in dressed] == (
        primary["dressed_five_by_six_raw_target_matrix"])
    assert rank(dressed) == 5
    det = determinant([row[:5] for row in dressed])
    assert str(det) == primary["first_five_dressed_columns_determinant"]
    manifest = source["ordered_columns"]
    indices = primary["h8_nine_coordinate_indices"]
    assert indices == [1, 2, 3, 16, 17, 18, 30, 35, 37]
    assert all(manifest[i]["first_height"] == 8 for i in indices)
    assert manifest[17]["payload_sha256"] == (
        json.loads((P06 / "actual-image-curvature-fourform-grade14-q2-theta18-00010-copies.json").read_text())
        ["entries"][1]["payload_sha256"])
    branches = {}
    for branch in ("plus", "minus"):
        basis = [[Fraction(x) for x in row]
                 for row in post["branches"][branch]["remaining_source_basis"]]
        assert len(basis) == 22 and rank(basis) == 22
        assert rank([[v[i] for i in indices] for v in basis]) == 9
        six = indices[3:]
        response = [[sum(row[k] * v[six[k]] for k in range(6)) for v in basis]
                    for row in dressed]
        assert rank(response) == 5
        branches[branch] = {"post_h6_dimension": 22,
                            "nine_h8_coordinates_projection_rank": 9,
                            "five_dressed_raw_target_rows_rank": 5}
    out = {
        "schema": "p06-grade10-h8-dressed-raw-independent-audit-v1",
        "passed": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (PRIMARY, OLD, SOURCE, POST, POST_AUDIT)},
        "archived_six_source_literal_target_rows": row_values,
        "dressed_five_by_six_matrix": dressed,
        "first_five_determinant": str(det),
        "branches": branches,
        "scope": "Independent literal right-Q/Clifford/PBW Fhat replay of all five selected archived grade14 h6 rows on six normalized source unit payloads, exact s-dressed grade10 mapping, and rank5 raw h8 lower bound on post-h6 22D. Three primitive h8 targets and all ambient h7 corrections remain open; no selector dimension drop.",
    }
    assert not OUT.exists()
    OUT.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
