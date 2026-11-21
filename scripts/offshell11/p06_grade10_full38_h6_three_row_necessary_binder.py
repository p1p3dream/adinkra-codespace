#!/usr/bin/env python3
"""Bind the grade-ten h6 three-row necessary reduction with ambient h5 rows."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import nullspace, rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
NAMES = [
    "actual-image-curvature-fourform-grade10-full38-post-h4-intersection-v1.json",
    "actual-image-curvature-fourform-grade10-post-h4-producer-independent-audit-v1.json",
    "actual-image-curvature-fourform-grade10-full38-h6-raw-three-row-preflight-v1.json",
    "actual-image-curvature-fourform-grade10-h6-raw-three-row-independent-audit-v1.json",
    "actual-image-curvature-fourform-grade10-h6-n5-three-row-indexed-v1.json",
    "actual-image-curvature-fourform-grade10-h6-n5-unrestricted-controls-independent-v1.json",
    "actual-image-selector-grade18-h4-n3-first-row-independent-audit.json",
    "actual-image-selector-grade14-h4-n3-first-raw-independent-audit.json",
    "actual-image-selector-grade14-h4-n3-second-raw-independent-audit.json",
    "actual-image-selector-grade18-h4-n1-weight-row-shortcut.json",
    "actual-image-selector-grade14-h2-n1-weight-row-independent-audit.json",
]
OUT = BASE / "actual-image-curvature-fourform-grade10-full38-h6-three-row-necessary-binder-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    files = [BASE / name for name in NAMES]
    documents = [json.loads(path.read_text()) for path in files]
    assert all(d["passed"] for d in documents)
    intersection, _, raw, _, n5, _, n3a, n3b, n3c, n1a, n1bc = documents
    rows = [(54817, 26898), (6169, 5739), (46241, 27058)]
    assert raw["selected_rows"] == n5["selected_rows"] == [list(x) for x in rows]
    assert n5["full_raw_target_weight_basis_zero"]
    assert [e["target_weight_columns_scanned_until_first_hit"] for e in n5["entries"]] == [9560,18681,18681,35808,103949]
    assert all(e["first_nonzero_raw_weight_basis"] is None for e in n5["entries"])
    for doc, row in zip((n3a,n3b,n3c), rows):
        items=[e for e in doc["entries"] if "sector" in e]
        assert len(items)==5 and all(e["unit_input_output"]==list(row) and e["all_rows_zero"] for e in items)
        assert [e["raw_target_weight_columns"] for e in items]==[1197,2447,2447,4791,13602]
    first_n1=[e for e in n1a["entries"] if e.get("unit_input")==rows[0][0] and e.get("unit_output")==rows[0][1] and "sector" in e]
    assert len(first_n1)==5 and all(e["first_nonzero_raw_weight_basis"] is None for e in first_n1)
    assert [e["target_weight_columns_scanned_until_first_hit"] for e in first_n1]==[24,63,63,135,351]
    for row in rows[1:]:
        item=next(e for e in n1bc["rows"] if (e["input"],e["output"])==row)
        assert item["raw_weight_counts"]==[24,63,63,135,351]
    branches={}
    for sign in ("plus","minus"):
        basis=[[Fraction(x) for x in row] for row in intersection["branches"][sign]["post_h4_basis"]]
        target=[[Fraction(x) for x in row] for row in raw["branches"][sign]["raw_h6_three_row_projected_vectors"]]
        assert len(basis)==25 and len(target)==3 and rank(target,25)==3
        null=nullspace(target,25)
        assert len(null)==22
        residual=[[sum(c[j]*basis[j][i] for j in range(25)) for i in range(38)] for c in null]
        assert rank(residual,38)==22
        assert all(sum(target[i][j]*c[j] for j in range(25))==0 for i in range(3) for c in null)
        branches[sign]={
            "post_h4_dimension":25,
            "h6_three_row_rank":3,
            "necessary_remaining_dimension":22,
            "remaining_source_basis":[[str(x) for x in row] for row in residual],
        }
    receipt={
        "schema":"p06-grade10-full38-h6-three-row-necessary-binder-v1",
        "passed":True,
        "scope":"Necessary selected-row 25-to-22 reduction on the full38 nonnull C_sigma kernel, common A'. Complete h5=N5+sN3+s^2N1 ambient type768 raw weight rows zero. Does not settle later heights, full selector, mixed grades or off-shell existence.",
        "ambient_h5_correction":"N5+sN3+s^2N1",
        "selected_rows":[list(x) for x in rows],
        "N5_raw_weight_columns_per_row":186679,
        "N3_raw_weight_columns_per_row":24484,
        "N1_raw_weight_columns_per_row":636,
        "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in files},
        "branches":branches,
    }
    OUT.write_text(json.dumps(receipt,sort_keys=True,separators=(",",":"))+"\n")
    print(OUT,sha(OUT))


if __name__=="__main__":main()
