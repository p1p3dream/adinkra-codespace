#!/usr/bin/env python3
"""Demonstrate that later selected source bases fail the corrected h6 row."""
from __future__ import annotations

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
CORRECTED = P06 / "actual-image-curvature-fourform-grade10-h6-three-row-two-rotor-independent-v2.json"
OLD = P06 / "actual-image-curvature-fourform-grade10-full38-h6-raw-three-row-preflight-v1.json"
SELECTED11 = P06 / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json"
SELECTED8 = P06 / "actual-image-curvature-fourform-grade10-selected11-all-image-factors-final-binder-v1.json"
SELECTED2 = P06 / "actual-image-curvature-fourform-grade10-selected8-h4-six-row-necessary-binder-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade10-h6-downstream-basis-invalidation-independent-v1.json"


def sha(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists()
    corrected, old, selected11, selected8, selected2 = [json.loads(p.read_text()) for p in
        (CORRECTED,OLD,SELECTED11,SELECTED8,SELECTED2)]
    assert all(d["passed"] for d in (corrected,old,selected11,selected8,selected2))
    assert corrected["h6_source_indices"] == old["h6_seven_column_indices"]
    indices = corrected["h6_source_indices"]
    branches = {}
    for sign in ("plus","minus"):
        eleven = [[Fraction(x) for x in v] for v in selected11["branches"][sign]["remaining_full38_source_basis"]]
        eight = [[Fraction(x) for x in v] for v in selected8["branches"][sign]["source_kernel_basis"]]
        two = [[Fraction(x) for x in v] for v in selected2["branches"][sign]["remaining_selected8_basis"]]
        full = [[sum(eight[i][k]*eleven[k][j] for k in range(11)) for j in range(38)]
                for i in range(8)]
        old_rows = [[sum(Fraction(row[k])*full[i][indices[k]] for k in range(7))
                     for i in range(8)] for row in old["raw_three_by_seven_matrix"]]
        assert all(not any(row) for row in old_rows)
        new_rows = [[sum(Fraction(row[k])*full[i][indices[k]] for k in range(7))
                     for i in range(8)] for row in corrected["corrected_three_by_seven_raw_matrix"]]
        assert all(x != 0 for x in new_rows[0])
        assert new_rows[1:] == old_rows[1:]
        on_two = [sum(two[i][k]*new_rows[0][k] for k in range(8)) for i in range(2)]
        assert all(on_two)
        branches[sign] = {"old_three_rows_zero_on_stale_selected8":True,
                          "corrected_first_row_on_stale_selected8":[str(x) for x in new_rows[0]],
                          "corrected_first_row_on_stale_selected2":[str(x) for x in on_two],
                          "all_eight_stale_basis_vectors_violate_corrected_h6":True}
    result = {"schema":"p06-grade10-h6-downstream-basis-invalidation-independent-v1",
              "passed":True,"branches":branches,
              "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in
                              (CORRECTED,OLD,SELECTED11,SELECTED8,SELECTED2)},
              "scope":"Algebraic dependency invalidation only. The archived later selected8 and selected2 bases satisfy the old erroneous h6 row but violate the corrected literal h6 row, so their necessary-source interpretation is suspended pending a rebuilt chain. Individual raw target and ambient-zero receipts remain arithmetic data."}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(OUT.relative_to(ROOT),sha(OUT))


if __name__=="__main__":main()
