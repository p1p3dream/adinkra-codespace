#!/usr/bin/env python3
"""Independent exact counterexample to the nine-channel h12 source projection."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PIVOTS = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-input0-module-rank-v1.json"
FULL = BASE / "actual-image-curvature-fourform-grade10-h12-full21-row0-2-dual-independent-v1.json"
BASIS = BASE / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json"
CLAIMS = [
    BASE / "actual-image-curvature-fourform-grade10-h12-selected11-input0-global-rank-independent-v1.json",
    BASE / "actual-image-curvature-fourform-grade10-h12-h14-selected11-joint-raw-independent-v1.json",
    BASE / "actual-image-curvature-fourform-grade10-h12-image-factor-linear-algebra-independent-v1.json",
    BASE / "actual-image-curvature-fourform-grade10-h12-h14-selected11-joint-raw-injectivity-v1.json",
    BASE / "actual-image-curvature-fourform-grade10-h12-selected11-image-factor-linear-algebra-v1.json",
]
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-nine-channel-projection-rejection-independent-v1.json"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def main():
    assert not OUT.exists()
    pivots, full, basis = [json.loads(path.read_text()) for path in (PIVOTS,FULL,BASIS)]
    assert all(item["passed"] for item in (pivots,full,basis))
    nine_indices = pivots["source_pivot_indices"]
    assert nine_indices == [1,2,3,10,11,12,15,17,26]
    projected = [Fraction(0) for _ in range(38)]
    for index,value in zip(nine_indices,pivots["pivot_channel_rows"][0]):
        projected[index] = Fraction(value)
    actual = [Fraction(0) for _ in range(38)]
    for row in full["source_rows"]:
        actual[row["index"]] = Fraction(row["raw_row_value"])
    assert all(actual[index] == projected[index] for index in nine_indices)
    omitted = [x-y for x,y in zip(actual,projected)]
    assert [index for index,value in enumerate(omitted) if value] == [13,14,16,18,25,28,29,30,34,35,37]
    branches = {}
    for sign in ("plus","minus"):
        columns = [[Fraction(value) for value in col] for col in
                   basis["branches"][sign]["remaining_full38_source_basis"]]
        assert len(columns) == 11 and all(len(col) == 38 for col in columns)
        nine_values = [dot(projected,col) for col in columns]
        full_values = [dot(actual,col) for col in columns]
        omitted_values = [dot(omitted,col) for col in columns]
        assert all(value == 0 for value in full_values)
        assert nine_values[1] == Fraction(334098631184969830400000,743771309057)
        assert omitted_values == [-value for value in nine_values]
        assert any(nine_values)
        contributors = {str(index): str(omitted[index]*columns[1][index])
                        for index in range(38) if omitted[index] and columns[1][index]}
        assert set(contributors) == {"13","16","18"}
        branches[sign] = {
            "selected_source_dimension": 11,
            "literal_row": [0,2],
            "counterexample_source_basis_column": 1,
            "nine_channel_projection": str(nine_values[1]),
            "omitted_channel_contribution": str(omitted_values[1]),
            "complete_21_channel_row": str(full_values[1]),
            "nonzero_omitted_contributors_on_column1": contributors,
            "complete_21_channel_row_zero_on_all11_basis_columns": True,
        }
    report = {
        "schema": "p06-grade10-h12-nine-channel-projection-rejection-independent-v1",
        "passed": True,
        "nine_pivot_indices": nine_indices,
        "omitted_nonzero_row_indices": [i for i,v in enumerate(omitted) if v],
        "branches": branches,
        "invalid_source_claim_sha256": {str(path.relative_to(ROOT)): sha(path) for path in CLAIMS},
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (PIVOTS,FULL,BASIS)},
        "scope": "Exact contradiction to treating the nine selected h12 source-channel target columns as the full h12 map on selected11. The independently audited full21 row0 to2 vanishes on every selected11 source basis vector, while its nine-channel projection is nonzero and exactly canceled by omitted channel contributions. Nine-channel physical stream values and their target-only ambient scans remain arithmetic data, but h12 rank9, joint h12/h14 injectivity, and the nine-output image-factor source claim must not be cited. No corrected full h12 rank or selector conclusion follows."
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
