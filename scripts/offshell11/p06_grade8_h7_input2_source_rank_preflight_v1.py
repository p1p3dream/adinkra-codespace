#!/usr/bin/env python3
"""Exact source-side rank gained by all h7 input-two literal outputs."""

import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from p06_grade8_h1_n0_type768_literal_independent_v1 import exact_rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade8-h7-input2-source-rank-preflight-v1.json"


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
    fwd = load("actual-image-curvature-fourform-grade8-h7-full37-input2-forward-v1.json")
    assert fwd["literal_input"] == 2 and len(fwd["rows"]) == 37
    assert fwd["right_q"] == [[32770, 1]]
    outputs = defaultdict(lambda: [Fraction(0)] * 47)
    for item in fwd["rows"]:
        index = item["source_index"]
        for state, value in item["full_output_numerator"]:
            assert outputs[state][index] == 0
            outputs[state][index] = Fraction(value, item["denominator"])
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

    branch_results = {}
    for branch in ("plus", "minus"):
        C = [item["row"] for item in rank["branches"][branch]["C_witnesses"]]
        base = C + h1 + h3 + h5 + h7 + circuits
        assert exact_rank(base) == 38
        echelon = []
        for row in base:
            insert(echelon, row)
        assert len(echelon) == 38
        gains = []
        for state in sorted(outputs):
            if insert(echelon, outputs[state]):
                gains.append(state)
        branch_results[branch] = {"starting_rank": 38,
                                  "rank_after_input2": len(echelon),
                                  "rank_gaining_input2_outputs": gains}
    assert branch_results["plus"] == branch_results["minus"]
    result = {
        "schema": "p06-grade8-h7-input2-source-rank-preflight-v1",
        "passed": True,
        "input2_output_count": len(outputs),
        "branches": branch_results,
        "source_dimension_after_input2_if_admissible": 47 - branch_results["plus"]["rank_after_input2"],
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, Path(__file__))},
        "scope": "Source-side exact rank of all h7 input-two output rows added to the independently correction-certified rank-38 baseline. These new rows have not been checked against ambient correction maps, so this is a preflight, not a new necessary parent bound.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(outputs), branch_results["plus"], flush=True)


if __name__ == "__main__":
    main()
