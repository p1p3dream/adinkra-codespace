#!/usr/bin/env python3
"""Bind three independent h7 target circuits after complete correction checks."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade8_h1_n0_type768_literal_independent_v1 import exact_rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade8-h7-three-circuit-full47-necessary-binder-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    paths = []

    def load(name):
        path = BASE / name
        paths.append(path)
        data = json.loads(path.read_text())
        assert data["passed"]
        return data

    def vector(data):
        assert data["source_channels_checked"] == 47
        row = [Fraction(0)] * 47
        for index, value in data["nonzero_source_values"]:
            row[index] = Fraction(value)
        return row

    rank = load("actual-image-curvature-fourform-grade8-full47-allcharge-remote-rank-v1.json")
    prior = load("actual-image-curvature-fourform-grade8-h7-seven-row-full47-necessary-binder-v2.json")
    circuits = load("actual-image-curvature-fourform-grade8-h5-seven-n0-circuits-v1.json")
    assert prior["selected_necessary_source_dimension_after_seven_h7_rows"] == 16
    circuit_rows = []
    for index in range(1, 4):
        source = load(f"actual-image-curvature-fourform-grade8-h7-circuit{index}-full47-linear-dual-probe-h7-v1.json")
        n6 = load(f"actual-image-curvature-fourform-grade8-h7-circuit{index}-n6-full-weight-screen-v1.json")
        n6_audit = load(f"actual-image-curvature-fourform-grade8-h7-circuit{index}-n6-independent-v1.json")
        assert source["radical_height"] == 7
        assert source["selected_row"] == circuits["circuits"][index - 1]
        assert n6["selected_row"] == source["selected_row"] == n6_audit["selected_row"]
        assert n6["full_raw_target_weight_basis_zero"]
        assert [item["target_weight_columns_scanned_until_first_hit"] for item in n6["entries"]] == [57415, 110271, 57415, 110271]
        assert [item["raw_target_weight_columns"] for item in n6_audit["entries"]] == [57415, 110271, 57415, 110271]
        assert all(item["all_rows_zero"] for item in n6_audit["entries"])
        for layer, counts, producer_suffix in (("n4", [13286, 25932, 13286, 25932], "indexed"),
                                               ("n2", [836, 1733, 836, 1733], "raw-screen")):
            producer = load(f"actual-image-curvature-fourform-grade8-h5-circuit{index}-{layer}-{producer_suffix}-v1.json")
            audit = load(f"actual-image-curvature-fourform-grade8-h5-circuit{index}-{layer}-independent-v1.json")
            assert [item["target_weight_columns_scanned_until_first_hit"] for item in producer["entries"] if "sector" in item] == counts
            assert [item["raw_target_weight_columns"] for item in audit["entries"]] == counts
            assert all(item["all_rows_zero"] for item in audit["entries"])
        circuit_rows.append(vector(source))
    h1 = [vector(load("actual-image-curvature-fourform-grade8-h1-row0-36851-full47-dual-probe-v1.json"))]
    h3 = []
    for output in (296, 872, 920, 10646, 38507):
        suffix = "dual" if output == 296 else "linear-dual"
        h3.append(vector(load(f"actual-image-curvature-fourform-grade8-h3-row0-{output}-full47-{suffix}-probe-v1.json")))
    for index in range(1, 4):
        h3.append(vector(load(f"actual-image-curvature-fourform-grade8-h3-circuit{index}-full47-linear-dual-probe-v1.json")))
    h5 = []
    for output in (296, 872, 10646, 386, 32771):
        suffix = "dual" if output == 296 else "linear-dual"
        h5.append(vector(load(f"actual-image-curvature-fourform-grade8-h5-row0-{output}-full47-{suffix}-probe-v1.json")))
    for index in range(1, 8):
        h5.append(vector(load(f"actual-image-curvature-fourform-grade8-h5-circuit{index}-full47-linear-dual-probe-v1.json")))
    h7 = [vector(load(f"actual-image-curvature-fourform-grade8-h7-row0-{output}-full47-dual-probe-h7-v1.json"))
          for output in (296, 872, 10646, 386, 32771, 920, 38507)]
    redundant_rows = [vector(load(f"actual-image-curvature-fourform-grade8-h7-circuit{index}-full47-linear-dual-probe-h7-v1.json"))
                      for index in range(4, 8)]
    branch_ranks = {}
    for branch in ("plus", "minus"):
        C = [item["row"] for item in rank["branches"][branch]["C_witnesses"]]
        base = C + h1 + h3 + h5 + h7
        ranks = [exact_rank(base + circuit_rows[:n]) for n in range(4)]
        assert ranks == [31, 32, 33, 34]
        assert exact_rank(base + circuit_rows + redundant_rows) == 34
        branch_ranks[branch] = ranks
    result = {
        "schema": "p06-grade8-h7-three-circuit-full47-necessary-binder-v1",
        "passed": True,
        "circuit_indices": [1, 2, 3],
        "ranks_by_branch_after_seven_literals": branch_ranks,
        "selected_necessary_source_dimension_after_three_circuits": 13,
        "N6_independent_raw_columns_checked_per_circuit": 335372,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, Path(__file__))},
        "scope": "Three full-47 h7 N0-null circuit rows with independent complete N6, N4, N2 and N0 checks. The remaining four tested circuits add no source rank after these three, but this is not a complete h7 selector or irreducibility.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), branch_ranks)


if __name__ == "__main__":
    main()
