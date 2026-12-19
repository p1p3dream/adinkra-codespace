#!/usr/bin/env python3
"""Exact rank census of the full actual h7 source support at input zero."""

import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from p06_grade8_h1_n0_type768_literal_independent_v1 import exact_rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade8-h7-full37-input0-forward-source-rank-census-v1.json"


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
    census = load("actual-image-curvature-fourform-grade8-full47-actual-radical-census-v1.json")
    partial = load("actual-image-curvature-fourform-grade8-h7-partial10-input0-outputs-v1.json")
    prior = load("actual-image-curvature-fourform-grade8-h7-partial74-full47-source-rank-census-v1.json")
    assert len(census["rows"]) == 47
    active = [row["source_index"] for row in census["rows"]
              if row["radical_support_counts"]["7"] > 0]
    assert len(active) == 37 and len(partial["rows"]) == 10
    assert partial["source_indices"] == [row["source_index"] for row in partial["rows"]]
    outputs = defaultdict(lambda: [Fraction(0)] * 47)
    sources = {}
    for item in partial["rows"]:
        sources[item["source_index"]] = item
    for index in active:
        if index in sources:
            continue
        item = load(f"actual-image-curvature-fourform-grade8-h7-source{index}-input0-output-probe-v1.json")
        assert item["source_index"] == index
        sources[index] = item
    assert set(sources) == set(active)
    for index, item in sources.items():
        assert item["literal_input"] == 0 if "literal_input" in item else True
        denominator = item["denominator"]
        assert denominator == 1 << (item.get("formal_degree", 0) // 2) if "formal_degree" in item else denominator > 0
        for state, value in item["full_output_numerator"]:
            assert outputs[state][index] == 0
            outputs[state][index] = Fraction(value, denominator)
    assert len(outputs) == 378
    partial_states = sorted({state for item in partial["rows"]
                             for state, _ in item["full_output_numerator"]})
    assert partial_states == prior["N0_zero_candidate_outputs"]
    for state in partial_states + [32771]:
        data = vector(f"actual-image-curvature-fourform-grade8-h7-row0-{state}-full47-dual-probe-h7-v1.json")
        assert outputs[state] == data, state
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

    def insert(echelon, row):
        v = list(map(Fraction, row))
        for pivot, basis in echelon:
            if v[pivot]:
                factor = v[pivot]
                v = [a - factor * b for a, b in zip(v, basis)]
        pivot = next((i for i, value in enumerate(v) if value), None)
        if pivot is None:
            return False
        factor = v[pivot]
        echelon.append((pivot, [value / factor for value in v]))
        echelon.sort(key=lambda x: x[0])
        return True

    order = partial_states + sorted(set(outputs) - set(partial_states))
    branch_results = {}
    for branch in ("plus", "minus"):
        C = [item["row"] for item in rank["branches"][branch]["C_witnesses"]]
        base = C + h1 + h3 + h5 + h7 + circuits
        assert exact_rank(base) == 36
        echelon = []
        for row in base:
            insert(echelon, row)
        assert len(echelon) == 36
        gains = []
        ranks = [36]
        for state in order:
            if insert(echelon, outputs[state]):
                gains.append(state)
            ranks.append(len(echelon))
        assert ranks[74] == 38
        assert ranks[:75] == prior["ranks_by_branch"][branch]
        branch_results[branch] = {"rank_after_partial74": ranks[74],
                                  "rank_after_all_outputs": ranks[-1],
                                  "rank_gaining_outputs": gains,
                                  "new_support_rank_gaining_outputs": [x for x in gains if x not in partial_states]}
    assert branch_results["plus"] == branch_results["minus"]
    result = {
        "schema": "p06-grade8-h7-full37-input0-forward-source-rank-census-v1",
        "passed": True,
        "actual_h7_active_source_indices": active,
        "active_source_count": len(active),
        "full_output_count": len(outputs),
        "prior_partial_output_count": len(partial_states),
        "new_output_count": len(outputs) - len(partial_states),
        "forward_dual_exact_agreement_outputs": partial_states + [32771],
        "branches": branch_results,
        "source_dimension_after_all_literal_rows_if_admissible": 47 - branch_results["plus"]["rank_after_all_outputs"],
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, Path(__file__))},
        "scope": "Exact full-47 source-side h7 input-zero output-rank census using forward images of all 37 actually active source channels. Forward/dual agreement is checked for 75 outputs. New rank-gaining literals have not been tested against ambient N0/N2/N4/N6 corrections, so these ranks are source-side upper bounds on admissible necessary rank only.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(outputs), branch_results["plus"], flush=True)


if __name__ == "__main__":
    main()
