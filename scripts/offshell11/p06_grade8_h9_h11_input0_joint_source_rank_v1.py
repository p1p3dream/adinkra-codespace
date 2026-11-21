#!/usr/bin/env python3
"""Joint exact source-side h9 and h11 input-zero rank after h7 rank 42."""

import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from p06_grade8_h1_n0_type768_literal_independent_v1 import exact_rank

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade8-h9-h11-input0-joint-source-rank-v1.json"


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
    prior = load("actual-image-curvature-fourform-grade8-h7-two-other-inputs-four-clean-necessary-binder-v1.json")
    h9_rank = load("actual-image-curvature-fourform-grade8-h9-input0-after42-source-rank-v1.json")
    maps = {}
    for height, count in ((9, 33), (11, 18)):
        data = load(f"actual-image-curvature-fourform-grade8-h{height}-active-input0-forward-v1.json")
        assert data["literal_input"] == 0 and len(data["rows"]) == count
        outputs = defaultdict(lambda: [Fraction(0)] * 47)
        for item in data["rows"]:
            for output, value in item["full_output_numerator"]:
                outputs[output][item["source_index"]] = Fraction(value, item["denominator"])
        maps[height] = outputs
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
    h7.extend(vector(f"actual-image-curvature-fourform-grade8-h7-row{state}-{output}-full47-dual-v1.json")
              for state, output in ((2, 298), (54817, 10512), (54817, 11088), (54817, 13890)))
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

    branches = {}
    for branch in ("plus", "minus"):
        C = [item["row"] for item in rank["branches"][branch]["C_witnesses"]]
        base = C + h1 + h3 + h5 + h7 + circuits
        assert exact_rank(base) == 42
        echelon = []
        for row in base:
            insert(echelon, row)
        assert len(echelon) == 42
        stages = {}
        for state in (9, 11):
            start = len(echelon)
            gains = []
            for output in sorted(maps[state]):
                if insert(echelon, maps[state][output]):
                    gains.append(output)
            stages[str(state)] = {"starting_rank": start, "rank_after": len(echelon),
                                  "rank_gaining_outputs": gains}
        assert prior["branches"][branch]["rank_after_clean_rows"] == 42
        assert stages["9"]["rank_after"] == h9_rank["branches"][branch]["0"]["rank_after"]
        branches[branch] = stages
    assert branches["plus"] == branches["minus"]
    result = {
        "schema": "p06-grade8-h9-h11-input0-joint-source-rank-v1",
        "passed": True,
        "output_counts": {str(state): len(outputs) for state, outputs in maps.items()},
        "branches": branches,
        "source_dimension_after_h11_input0_if_admissible": 47 - branches["plus"]["11"]["rank_after"],
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, Path(__file__))},
        "scope": "Exact source-side h9 and h11 input-zero rank preflight after the correction-certified h7 rank-42 baseline. Ambient corrections, independent duals and the full selector are untested; no new necessary parent bound is asserted.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), branches["plus"], flush=True)


if __name__ == "__main__":
    main()
