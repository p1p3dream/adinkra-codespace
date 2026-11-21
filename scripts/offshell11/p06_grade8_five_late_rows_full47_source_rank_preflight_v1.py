#!/usr/bin/env python3
"""Exact full-47 source-rank preflight for five late selected rows."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade8_h1_n0_type768_literal_independent_v1 import exact_rank

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade8-five-late-rows-full47-source-rank-preflight-v1.json"
ROWS = ((1, 0, 2), (1, 0, 32771), (9, 0, 2),
        (9, 0, 32771), (11, 0, 2))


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
    h1_binder = load("actual-image-curvature-fourform-grade8-h1-two-new-literals-after42-necessary-binder-v1.json")
    prior = load("actual-image-curvature-fourform-grade8-h7-two-other-inputs-four-clean-necessary-binder-v1.json")
    h1 = [vector("actual-image-curvature-fourform-grade8-h1-row0-36851-full47-dual-probe-v1.json")]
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
    late = []
    for height, state, output in ROWS:
        row = vector(f"actual-image-curvature-fourform-grade8-h{height}-row{state}-{output}-full47-dual-v1.json")
        forward = load(f"actual-image-curvature-fourform-grade8-h{height}-active-input{state}-forward-v1.json")
        fwd = [Fraction(0)] * 47
        for item in forward["rows"]:
            fwd[item["source_index"]] = Fraction(
                dict(item["full_output_numerator"]).get(output, 0), item["denominator"])
        assert fwd == row
        late.append(row)
    branches = {}
    for branch in ("plus", "minus"):
        C = [item["row"] for item in rank["branches"][branch]["C_witnesses"]]
        rows = C + h1 + h3 + h5 + h7 + circuits + four
        assert exact_rank(rows) == prior["branches"][branch]["rank_after_clean_rows"] == 42
        ranks = [42]
        for row in late:
            rows.append(row)
            ranks.append(exact_rank(rows))
        assert ranks == [42, 43, 44, 45, 46, 47]
        assert h1_binder["ranks_by_branch"][branch] == ranks[:3]
        branches[branch] = ranks
    result = {
        "schema": "p06-grade8-five-late-rows-full47-source-rank-preflight-v1",
        "passed": True,
        "source_channels": 47,
        "selected_rows": [[height, state, output] for height, state, output in ROWS],
        "exact_source_ranks_by_branch": branches,
        "source_dimension_after_all_five_rows_if_admissible": 0,
        "correction_status": {
            "h1_rows": "certified necessary via complete N0 screens",
            "h9_rows": "N8 full correction replay pending",
            "h11_row": "N8 and N10 full correction binding pending",
        },
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, Path(__file__))},
        "scope": "Exact full-47 source-side rank preflight. The first two h1 rows are correction-certified; the h9 and h11 rows are not yet admissible necessary conditions. Rank 47 here does not exclude the parent family or prove irreducibility.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), branches["plus"], flush=True)


if __name__ == "__main__":
    main()
