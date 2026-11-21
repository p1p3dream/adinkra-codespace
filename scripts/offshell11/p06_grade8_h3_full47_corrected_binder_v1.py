#!/usr/bin/env python3
"""Rebind h1 and h3 necessary rows using complete 47-channel source vectors."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade8_h1_n0_type768_literal_independent_v1 import exact_rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
RANK = BASE / "actual-image-curvature-fourform-grade8-full47-allcharge-remote-rank-v1.json"
H1 = BASE / "actual-image-curvature-fourform-grade8-h1-row0-36851-full47-dual-probe-v1.json"
H1_CORRECTION = BASE / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-first-necessary-binder-independent-v1.json"
OLD = BASE / "actual-image-curvature-fourform-grade8-h3-full8-necessary-binder-v1.json"
CIRCUITS = BASE / "actual-image-curvature-fourform-grade8-h3-three-primitive-n0-circuits-v1.json"
PARTIAL_DUALS = BASE / "actual-image-curvature-fourform-grade8-h3-three-primitive-circuit-duals-independent-v1.json"
N2_PRODUCER = BASE / "actual-image-curvature-fourform-grade8-h3-three-primitive-circuits-n2-raw-screen-v1.json"
N2_AUDIT = BASE / "actual-image-curvature-fourform-grade8-h3-three-primitive-circuits-n2-independent-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade8-h3-full47-corrected-binder-v1.json"
LITERALS = (296, 872, 920, 10646, 38507)
H3_INDICES = (17, 18, 19, 20, 21, 34, 35, 36)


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
    paths = [RANK, H1, H1_CORRECTION, OLD, CIRCUITS, PARTIAL_DUALS,
             N2_PRODUCER, N2_AUDIT]
    rank, h1_probe, h1_correction, old, circuits, partial_duals, n2, n2_audit = [
        json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in
               (rank, h1_probe, h1_correction, old, circuits, partial_duals,
                n2, n2_audit))
    assert h1_probe["radical_height"] == 1
    h1_row = vector(h1_probe)
    assert h1_row[28] == 925650 and sum(value != 0 for value in h1_row) == 1
    assert len(n2_audit["entries"]) == 12
    assert all(item["all_rows_zero"] for item in n2_audit["entries"])
    assert circuits["circuit_N0_real_columns_checked"] == 48
    rows = []
    for output in LITERALS:
        probe_path = BASE / (f"actual-image-curvature-fourform-grade8-h3-row0-{output}-full47-dual-probe-v1.json"
                             if output == 296 else
                             f"actual-image-curvature-fourform-grade8-h3-row0-{output}-full47-linear-dual-probe-v1.json")
        partial_path = BASE / f"actual-image-curvature-fourform-grade8-h3-row0-{output}-dual-independent-v1.json"
        correction_path = BASE / f"actual-image-curvature-fourform-grade8-h3-row0-{output}-first-necessary-independent-v2.json"
        probe, partial, correction = [json.loads(path.read_text()) for path in
                                      (probe_path, partial_path, correction_path)]
        assert probe["radical_height"] == 3
        assert correction["passed"] and correction["N2_complete_raw_target_weight_columns"] == 5138
        assert correction["N0_type768_real_imag_zero_checks"] == 48
        row = vector(probe)
        assert [row[item["source_index"]] for item in partial["values"]] == [
            Fraction(item["value"]) for item in partial["values"]]
        rows.append(row)
        paths.extend((probe_path, partial_path, correction_path))
    for index in range(1, 4):
        probe_path = BASE / f"actual-image-curvature-fourform-grade8-h3-circuit{index}-full47-linear-dual-probe-v1.json"
        probe = json.loads(probe_path.read_text())
        assert probe["radical_height"] == 3
        row = vector(probe)
        partial = partial_duals["rows"][index - 1]
        assert [row[i] for i in H3_INDICES] == [
            Fraction(value) for _, value in partial["source_values"]]
        rows.append(row)
        paths.append(probe_path)
    assert exact_rank(rows) == 8
    branch_ranks = {}
    for branch in ("plus", "minus"):
        C = [item["row"] for item in rank["branches"][branch]["C_witnesses"]]
        prefix = C + [h1_row]
        ranks = [exact_rank(C), exact_rank(prefix)]
        for row in rows:
            prefix.append(row)
            ranks.append(exact_rank(prefix))
        assert ranks == list(range(3, 13))
        branch_ranks[branch] = ranks
    result = {
        "schema": "p06-grade8-h3-full47-corrected-binder-v1",
        "passed": True,
        "source_channels_per_row": 47,
        "literal_rows": [[0, output] for output in LITERALS],
        "N0_null_circuits": circuits["circuits"],
        "h3_selected_row_exact_rank": 8,
        "ranks_by_branch": branch_ranks,
        "selected_necessary_source_dimensions": list(range(44, 34, -1)),
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, Path(__file__))},
        "scope": "Corrected full-47 source vectors restore the selected C_sigma plus h1 plus eight h3 row ranks. The old eight-channel vectors omitted dressed-source entries. Later heights, full selector and irreducibility remain open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), branch_ranks)


if __name__ == "__main__":
    main()
