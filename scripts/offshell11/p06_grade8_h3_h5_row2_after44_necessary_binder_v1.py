#!/usr/bin/env python3
"""Bind two correction-clean h3 and h5 rows after rank 44."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade8_h1_n0_type768_literal_independent_v1 import exact_rank

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade8-h3-h5-row2-after44-necessary-binder-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    paths = []

    def load(name):
        path = BASE / name
        paths.append(path)
        data = json.loads(path.read_text())
        assert data["passed"], name
        return data

    def vector(name):
        data = load(name)
        assert data["source_channels_checked"] == 47
        row = [Fraction(0)] * 47
        for index, value in data["nonzero_source_values"]:
            row[index] = Fraction(value)
        return row

    rank = load("actual-image-curvature-fourform-grade8-full47-allcharge-remote-rank-v1.json")
    prior = load("actual-image-curvature-fourform-grade8-h1-two-new-literals-after42-necessary-binder-v1.json")
    preflight = load("actual-image-curvature-fourform-grade8-h3-h5-full-input0-after44-source-rank-v1.json")
    new = []
    for height in (3, 5):
        output = 2
        forward = load(f"actual-image-curvature-fourform-grade8-h{height}-active-input0-forward-v1.json")
        assert forward["literal_input"] == 0
        row = vector(f"actual-image-curvature-fourform-grade8-h{height}-row0-{output}-full47-dual-v1.json")
        fwd = [Fraction(0)] * 47
        for item in forward["rows"]:
            fwd[item["source_index"]] = Fraction(
                dict(item["full_output_numerator"]).get(output, 0), item["denominator"])
        assert fwd == row
        n0 = load(f"actual-image-curvature-fourform-grade8-h{height}-row0-{output}-n0-type768-screen-v1.json")
        assert n0["literal_row"] == [0, output]
        assert n0["N0_relevant_type768_zero"]
        assert n0["N0_type768_complex_columns_checked"] == 24
        assert n0["one_record_mutation_canary"] is not None
        n2 = load(f"actual-image-curvature-fourform-grade8-h{height}-row0-{output}-n2-screen-v1.json")
        assert n2["N2_raw_target_weight_zero"]
        assert [x["raw_target_weight_columns"] for x in n2["entries"]] == [836, 1733, 836, 1733]
        if height == 5:
            n4 = load(f"actual-image-curvature-fourform-grade8-h5-row0-{output}-n4-indexed-v1.json")
            n4_ind = load(f"actual-image-curvature-fourform-grade8-h5-row0-{output}-n4-independent-v1.json")
            assert n4["full_raw_target_weight_basis_zero"]
            assert [x["target_weight_columns_scanned_until_first_hit"] for x in n4["entries"] if "sector" in x] == [13286, 25932, 13286, 25932]
            assert [x["raw_target_weight_columns"] for x in n4_ind["entries"]] == [13286, 25932, 13286, 25932]
        new.append(row)
    h1 = [vector("actual-image-curvature-fourform-grade8-h1-row0-36851-full47-dual-probe-v1.json")]
    h1.extend(vector(f"actual-image-curvature-fourform-grade8-h1-row0-{output}-full47-dual-v1.json")
              for output in (2, 32771))
    h3 = []
    for output in (296, 872, 920, 10646, 38507):
        suffix = "dual" if output == 296 else "linear-dual"
        h3.append(vector(f"actual-image-curvature-fourform-grade8-h3-row0-{output}-full47-{suffix}-probe-v1.json"))
    for index in range(1, 4):
        h3.append(vector(f"actual-image-curvature-fourform-grade8-h3-circuit{index}-full47-linear-dual-probe-v1.json"))
    h5 = []
    for output in (296, 872, 10646, 386, 32771):
        suffix = "dual" if output == 296 else "linear-dual"
        h5.append(vector(f"actual-image-curvature-fourform-grade8-h5-row0-{output}-full47-{suffix}-probe-v1.json"))
    for index in range(1, 8):
        h5.append(vector(f"actual-image-curvature-fourform-grade8-h5-circuit{index}-full47-linear-dual-probe-v1.json"))
    h7 = [vector(f"actual-image-curvature-fourform-grade8-h7-row0-{output}-full47-dual-probe-h7-v1.json")
          for output in (296, 872, 10646, 386, 32771, 920, 38507, 2, 2450, 962, 2465)]
    circuits = [vector(f"actual-image-curvature-fourform-grade8-h7-circuit{index}-full47-linear-dual-probe-h7-v1.json")
                for index in range(1, 4)]
    four = [vector(f"actual-image-curvature-fourform-grade8-h7-row{state}-{output}-full47-dual-v1.json")
            for state, output in ((2, 298), (54817, 10512), (54817, 11088), (54817, 13890))]
    branches = {}
    for branch in ("plus", "minus"):
        C = [item["row"] for item in rank["branches"][branch]["C_witnesses"]]
        rows = C + h1 + h3 + h5 + h7 + circuits + four
        assert exact_rank(rows) == prior["ranks_by_branch"][branch][-1] == 44
        ranks = [44]
        for row in new:
            rows.append(row)
            ranks.append(exact_rank(rows))
        assert ranks == [44, 45, 46]
        assert preflight["branches"][branch]["3"]["rank_after"] == 45
        assert preflight["branches"][branch]["5"]["rank_after"] == 46
        branches[branch] = ranks
    result = {
        "schema": "p06-grade8-h3-h5-row2-after44-necessary-binder-v1",
        "passed": True,
        "selected_rows": [[3, 0, 2], [5, 0, 2]],
        "source_channels": 47,
        "ranks_by_branch": branches,
        "selected_necessary_source_dimension": 1,
        "N0_relevant_complex_columns_per_row": 24,
        "N2_raw_target_weight_columns_per_row": 5138,
        "N4_independent_raw_target_weight_columns_h5": 78436,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, Path(__file__))},
        "scope": "Two exact h3 and h5 input-zero literal rows for the homogeneous strict regular-G4 grade-eight family, added to the certified rank-44 conditions. Both have full-47 forward/dual agreement, complete N0 and N2 zero; the h5 row has independent complete N4 zero. Selected necessary rank reaches 46 in both sign branches, leaving one source dimension. The h11 correction gate, full selector, other parent classes and irreducibility remain open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), branches["plus"], flush=True)


if __name__ == "__main__":
    main()
