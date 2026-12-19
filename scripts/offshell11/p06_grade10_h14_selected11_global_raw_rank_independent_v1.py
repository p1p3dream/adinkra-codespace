#!/usr/bin/env python3
"""Independent source-factorization upper bound and literal-row lower bound."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRODUCER = BASE / "actual-image-curvature-fourform-grade10-h14-selected11-global-raw-rank-v1.json"
BASIS = BASE / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json"
JETS = BASE / "actual-image-curvature-fourform-grade10-h14-actual-source-jets-on-h12-kernel-v1.json"
JETS_AUDIT = BASE / "actual-image-curvature-fourform-grade10-h14-all17-actual-jets-independent-v2.json"
HEIGHT = BASE / "actual-image-curvature-fourform-grade10-height-formula-v3-independent-audit.json"
ROWS = [BASE / f"actual-image-curvature-fourform-grade10-h14-full17-row{s}-{t}-dual-v1.json"
        for s, t in ((0, 296), (2452, 5259))]
ROW_AUDIT = BASE / "actual-image-curvature-fourform-grade10-h14-selected11-raw-rowspan-independent-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h14-selected11-global-raw-rank-independent-v1.json"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read(path):
    data = json.loads(path.read_text())
    assert data["passed"]
    return data


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def fraction_json(x):
    return [x.numerator, x.denominator]


def main():
    assert not OUT.exists()
    paths = [PRODUCER, BASIS, JETS, JETS_AUDIT, HEIGHT, ROW_AUDIT, *ROWS]
    data = {p: read(p) for p in paths}
    for name, digest in data[PRODUCER]["input_sha256"].items():
        assert sha(ROOT / name) == digest
    jets = data[JETS]["active_h14_sources"]
    assert len(jets) == 17 and [x["source_index"] for x in jets] == sorted(
        x["source_index"] for x in jets)
    support = {int(k): v for k, v in data[JETS_AUDIT]["active_h14_split_supports"].items()}
    assert [x["filtered_split_support"] for x in jets] == [support[x["source_index"]] for x in jets]
    live = [x["source_index"] for x in jets if x["filtered_split_support"]]
    dead = [x["source_index"] for x in jets if not x["filtered_split_support"]]
    assert live == [4, 5, 6, 7, 19, 20, 21, 22, 23, 31, 32]
    assert dead == [0, 8, 9, 24, 33, 36]
    assert all(x["split_sha256"] == hashlib.sha256(b"").hexdigest()
               for x in jets if x["source_index"] in dead)
    assert data[HEIGHT]["passed"]

    raw = [[Fraction(v) for v in data[path]["full38_raw_target_row"]] for path in ROWS]
    assert all(len(row) == 38 for row in raw)
    branches = {}
    for sign in ("plus", "minus"):
        basis = [[Fraction(v) for v in column] for column in
                 data[BASIS]["branches"][sign]["remaining_full38_source_basis"]]
        assert len(basis) == 11 and all(len(column) == 38 for column in basis)
        coordinates = {i: [column[i] for column in basis] for i in live}
        a, b = coordinates[4], coordinates[7]
        det = a[0] * b[1] - a[1] * b[0]
        assert det
        for row in coordinates.values():
            x = (row[0] * b[1] - row[1] * b[0]) / det
            y = (a[0] * row[1] - a[1] * row[0]) / det
            assert row == [x * aa + y * bb for aa, bb in zip(a, b)]
        literal = [[dot(row, column) for column in basis] for row in raw]
        lower_det = literal[0][0] * literal[1][1] - literal[0][1] * literal[1][0]
        assert lower_det
        assert data[PRODUCER]["branches"][sign]["actual_live_channel_coordinate_rank"] == 2
        assert data[PRODUCER]["branches"][sign]["literal_raw_target_rank"] == 2
        assert data[PRODUCER]["branches"][sign]["complete_all_input_all_output_raw_target_rank"] == 2
        branches[sign] = {
            "selected_source_dimension": 11,
            "h14_actual_live_channels": len(live),
            "coordinate_pivot_channels": [4, 7],
            "coordinate_pivot_minor_columns01": fraction_json(det),
            "all_live_coordinate_rows_in_pivot_span": True,
            "two_literal_full_pbw_rows": [[0, 296], [2452, 5259]],
            "literal_pivot_minor_columns01": fraction_json(lower_det),
            "global_raw_rank": 2,
            "global_raw_kernel_dimension": 9,
        }
    assert branches["plus"]["coordinate_pivot_minor_columns01"] == [
        57014666038817751875, 29618360248276096]
    assert branches["minus"]["coordinate_pivot_minor_columns01"] == [
        505716542501093430000, 1014356174463431107]
    report = {
        "schema": "p06-grade10-h14-selected11-global-raw-rank-independent-v1",
        "passed": True,
        "actual_live_h14_source_indices": live,
        "actual_zero_h14_source_indices": dead,
        "branches": branches,
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in paths},
        "scope": "On the certified selected11 source family, all17 actual h14 filtered source jets have only eleven nonzero channels. Their coordinate map has rank2 by an independent two-pivot span replay, bounding every full-PBW output row across all inputs/charges. Two previously audited literal rows have independent rank2, hence complete raw h14 target rank2 and kernel9. Ambient correction quotient, selector and other heights remain open."
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
