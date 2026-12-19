#!/usr/bin/env python3
"""Rebind h5 necessary rows using complete 47-channel source vectors."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade8_h1_n0_type768_literal_independent_v1 import exact_rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
RANK = BASE / "actual-image-curvature-fourform-grade8-full47-allcharge-remote-rank-v1.json"
H1 = BASE / "actual-image-curvature-fourform-grade8-h1-row0-36851-full47-dual-probe-v1.json"
H3 = BASE / "actual-image-curvature-fourform-grade8-h3-full47-corrected-binder-v1.json"
OLD_H5 = BASE / "actual-image-curvature-fourform-grade8-h5-full12-necessary-binder-v1.json"
PARTIAL_DUALS = BASE / "actual-image-curvature-fourform-grade8-h5-seven-circuit-duals-independent-v1.json"
CIRCUITS = BASE / "actual-image-curvature-fourform-grade8-h5-seven-n0-circuits-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade8-h5-full47-corrected-binder-v1.json"
H3_LITERALS = (296, 872, 920, 10646, 38507)
H5_LITERALS = (296, 872, 10646, 386, 32771)
H5_INDICES = (8, 9, 10, 11, 12, 13, 29, 30, 31, 32, 40, 41)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def vector(probe):
    assert probe["passed"] and probe["source_channels_checked"] == 47
    row = [Fraction(0)] * 47
    for index, value in probe["nonzero_source_values"]:
        row[index] = Fraction(value)
    return row


def main():
    assert not OUT.exists()
    paths = [RANK, H1, H3, OLD_H5, PARTIAL_DUALS, CIRCUITS]
    rank, h1, h3, old_h5, partial_duals, circuits = [
        json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in
               (rank, h1, h3, old_h5, partial_duals, circuits))
    assert h3["selected_necessary_source_dimensions"][-1] == 35
    assert old_h5["selected_necessary_source_dimensions_after_h3"][-1] == 23
    h1_row = vector(h1)
    h3_rows = []
    for output in H3_LITERALS:
        path = BASE / (f"actual-image-curvature-fourform-grade8-h3-row0-{output}-full47-dual-probe-v1.json"
                       if output == 296 else
                       f"actual-image-curvature-fourform-grade8-h3-row0-{output}-full47-linear-dual-probe-v1.json")
        probe = json.loads(path.read_text())
        assert probe["radical_height"] == 3
        h3_rows.append(vector(probe))
        paths.append(path)
    for index in range(1, 4):
        path = BASE / f"actual-image-curvature-fourform-grade8-h3-circuit{index}-full47-linear-dual-probe-v1.json"
        probe = json.loads(path.read_text())
        assert probe["radical_height"] == 3
        h3_rows.append(vector(probe))
        paths.append(path)
    assert exact_rank(h3_rows) == 8
    h5_rows = []
    for output in H5_LITERALS:
        probe_path = BASE / (f"actual-image-curvature-fourform-grade8-h5-row0-{output}-full47-dual-probe-v1.json"
                             if output == 296 else
                             f"actual-image-curvature-fourform-grade8-h5-row0-{output}-full47-linear-dual-probe-v1.json")
        partial_path = BASE / f"actual-image-curvature-fourform-grade8-h5-row0-{output}-dual-independent-v1.json"
        probe, partial = [json.loads(path.read_text()) for path in
                          (probe_path, partial_path)]
        assert probe["radical_height"] == 5
        row = vector(probe)
        assert [row[item["source_index"]] for item in partial["values"]] == [
            Fraction(item["value"]) for item in partial["values"]]
        h5_rows.append(row)
        paths.extend((probe_path, partial_path))
    for index in range(1, 8):
        path = BASE / f"actual-image-curvature-fourform-grade8-h5-circuit{index}-full47-linear-dual-probe-v1.json"
        probe = json.loads(path.read_text())
        assert probe["radical_height"] == 5
        row = vector(probe)
        partial = partial_duals["rows"][index - 1]
        assert [row[i] for i in H5_INDICES] == [
            Fraction(value) for _, value in partial["source_values"]]
        assert partial["circuit"] == circuits["circuits"][index - 1]
        h5_rows.append(row)
        paths.append(path)
    assert exact_rank(h5_rows) == 12
    branch_ranks = {}
    for branch in ("plus", "minus"):
        C = [item["row"] for item in rank["branches"][branch]["C_witnesses"]]
        prefix = C + [h1_row] + h3_rows
        assert exact_rank(prefix) == 12
        ranks = [12]
        for row in h5_rows:
            prefix.append(row)
            ranks.append(exact_rank(prefix))
        assert ranks == list(range(12, 25))
        branch_ranks[branch] = ranks
    result = {
        "schema": "p06-grade8-h5-full47-corrected-binder-v1",
        "passed": True,
        "source_channels_per_row": 47,
        "literal_rows": [[0, output] for output in H5_LITERALS],
        "N0_null_circuits": circuits["circuits"],
        "h5_selected_row_exact_rank": 12,
        "ranks_by_branch_after_h3": branch_ranks,
        "selected_necessary_source_dimensions_after_h3": list(range(35, 22, -1)),
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, Path(__file__))},
        "scope": "Corrected full-47 source vectors restore the selected C_sigma plus h1 plus h3 plus twelve h5 row ranks. Earlier twelve-channel vectors omitted contributions from other dressed channels. Later heights, full selector and irreducibility remain open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), branch_ranks)


if __name__ == "__main__":
    main()
