#!/usr/bin/env python3
"""Rank all N0-zero literal outputs in the saved partial h7 target support."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade8_h1_n0_type768_literal_independent_v1 import exact_rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade8-h7-partial74-full47-source-rank-census-v1.json"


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

    def vector(name):
        data = load(name)
        assert data["source_channels_checked"] == 47
        row = [Fraction(0)] * 47
        for index, value in data["nonzero_source_values"]:
            row[index] = Fraction(value)
        return row

    rank = load("actual-image-curvature-fourform-grade8-full47-allcharge-remote-rank-v1.json")
    prior = load("actual-image-curvature-fourform-grade8-h7-row0-2450-full47-necessary-binder-v1.json")
    partial = load("actual-image-curvature-fourform-grade8-h7-partial10-input0-outputs-v1.json")
    n0 = load("actual-image-curvature-fourform-grade8-h7-partial74-n0-zero-census-v1.json")
    assert n0["all_74_relevant_N0_zero"]
    assert prior["selected_necessary_source_dimension_after_row2450"] == 11
    partial_outputs = {state for item in partial["rows"]
                       for state, _ in item["full_output_numerator"]}
    candidates = sorted(partial_outputs)
    assert len(candidates) == 74 and candidates == n0["partial_output_states"]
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
          for output in (296, 872, 10646, 386, 32771, 920, 38507, 2, 2450)]
    circuits = [vector(f"actual-image-curvature-fourform-grade8-h7-circuit{index}-full47-linear-dual-probe-h7-v1.json")
                for index in range(1, 4)]
    candidate_rows = [vector(f"actual-image-curvature-fourform-grade8-h7-row0-{output}-full47-dual-probe-h7-v1.json")
                      for output in candidates]
    branch_ranks = {}
    for branch in ("plus", "minus"):
        C = [item["row"] for item in rank["branches"][branch]["C_witnesses"]]
        rows = C + h1 + h3 + h5 + h7 + circuits
        assert exact_rank(rows) == 36
        ranks = [36]
        for row in candidate_rows:
            rows.append(row)
            ranks.append(exact_rank(rows))
        branch_ranks[branch] = ranks
    gains = [output for i, output in enumerate(candidates)
             if branch_ranks["plus"][i + 1] > branch_ranks["plus"][i]]
    assert branch_ranks["plus"] == branch_ranks["minus"]
    result = {
        "schema": "p06-grade8-h7-partial74-full47-source-rank-census-v1",
        "passed": True,
        "partial_output_count": 74,
        "N0_zero_candidate_outputs": candidates,
        "ranks_by_branch": branch_ranks,
        "new_source_rank_outputs": gains,
        "selected_necessary_source_dimension_before_candidates": 11,
        "source_dimension_after_all_candidate_rows_if_admissible": 47 - branch_ranks["plus"][-1],
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, Path(__file__))},
        "scope": "Exact full-47 source-rank census for all 74 literals in the saved partial h7 target support. N0 zero is separately bound for all 74, but N2, N4 and N6 correction admissibility is not inferred for new rank-gaining outputs.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), gains, branch_ranks["plus"][-1])


if __name__ == "__main__":
    main()
