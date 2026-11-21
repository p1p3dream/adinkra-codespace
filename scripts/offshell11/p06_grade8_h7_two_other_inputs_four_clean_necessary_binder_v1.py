#!/usr/bin/env python3
"""Bind four correction-clean h7 rows at two nonzero Fock inputs."""

import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from p06_grade8_h1_n0_type768_literal_independent_v1 import exact_rank

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade8-h7-two-other-inputs-four-clean-necessary-binder-v1.json"
SELECTED = ((2, 298), (54817, 10512), (54817, 11088), (54817, 13890))
N2_COUNTS = [836, 1733, 836, 1733]
N4_COUNTS = [13286, 25932, 13286, 25932]
N6_COUNTS = [57415, 110271, 57415, 110271]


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
    source_preflight = load("actual-image-curvature-fourform-grade8-h7-input2-54817-joint-source-rank-v1.json")
    maps = {}
    n0_clean_counts = {}
    for state in (2, 54817):
        data = load(f"actual-image-curvature-fourform-grade8-h7-full37-input{state}-forward-v1.json")
        assert data["literal_input"] == state and len(data["rows"]) == 37
        outputs = defaultdict(lambda: [Fraction(0)] * 47)
        for item in data["rows"]:
            for output, value in item["full_output_numerator"]:
                outputs[output][item["source_index"]] = Fraction(value, item["denominator"])
        n0_clean = []
        for output in sorted(outputs):
            receipt = load(f"actual-image-curvature-fourform-grade8-h7-row{state}-{output}-n0-type768-screen-v1.json")
            assert receipt["literal_row"] == [state, output]
            assert receipt["N0_type768_complex_columns_checked"] == 24
            if receipt["N0_relevant_type768_zero"]:
                n0_clean.append(output)
        maps[state] = outputs, n0_clean
        n0_clean_counts[str(state)] = len(n0_clean)
    assert n0_clean_counts == {"2": 8, "54817": 68}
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

    clean_branches = {}
    for branch in ("plus", "minus"):
        C = [item["row"] for item in rank["branches"][branch]["C_witnesses"]]
        base = C + h1 + h3 + h5 + h7 + circuits
        assert exact_rank(base) == 38
        echelon = []
        for row in base:
            insert(echelon, row)
        assert len(echelon) == 38
        gains = []
        stages = {}
        for state in (2, 54817):
            start = len(echelon)
            for output in maps[state][1]:
                if insert(echelon, maps[state][0][output]):
                    gains.append([state, output, len(echelon)])
            stages[str(state)] = {"starting_rank": start, "rank_after_N0_clean_literals": len(echelon)}
        clean_branches[branch] = {"stages": stages, "rank_gaining_clean_rows": gains,
                                  "rank_after_clean_rows": len(echelon)}
    assert clean_branches["plus"] == clean_branches["minus"]
    assert clean_branches["plus"]["rank_gaining_clean_rows"] == [
        [2, 298, 39], [54817, 10512, 40], [54817, 11088, 41], [54817, 13890, 42]]
    assert clean_branches["plus"]["rank_after_clean_rows"] == 42
    assert source_preflight["branches"]["plus"]["54817"]["rank_after"] == 42

    correction_receipts = {}
    for state, output in SELECTED:
        forward = maps[state][0][output]
        dual = vector(f"actual-image-curvature-fourform-grade8-h7-row{state}-{output}-full47-dual-v1.json")
        assert forward == dual
        prefix = f"actual-image-curvature-fourform-grade8-h7-row{state}-{output}"
        n0 = load(f"{prefix}-n0-type768-screen-v1.json")
        n2 = load(f"{prefix}-n2-screen-v1.json")
        n4 = load(f"{prefix}-n4-indexed-v1.json")
        n4_ind = load(f"{prefix}-n4-independent-v1.json")
        n6 = load(f"{prefix}-n6-full-weight-screen-v1.json")
        n6_ind = load(f"{prefix}-n6-independent-v1.json")
        assert n0["N0_relevant_type768_zero"] and n0["N0_type768_complex_columns_checked"] == 24
        assert n2["N2_raw_target_weight_zero"]
        assert [x["raw_target_weight_columns"] for x in n2["entries"]] == N2_COUNTS
        assert n4["full_raw_target_weight_basis_zero"]
        assert [x["target_weight_columns_scanned_until_first_hit"] for x in n4["entries"] if "sector" in x] == N4_COUNTS
        assert [x["raw_target_weight_columns"] for x in n4_ind["entries"]] == N4_COUNTS
        assert n6["full_raw_target_weight_basis_zero"]
        assert [x["target_weight_columns_scanned_until_first_hit"] for x in n6["entries"]] == N6_COUNTS
        assert [x["raw_target_weight_columns"] for x in n6_ind["entries"]] == N6_COUNTS
        correction_receipts[f"{state}->{output}"] = {
            "N0_complex_columns": 24,
            "N2_raw_columns": sum(N2_COUNTS),
            "N4_raw_columns_each_implementation": sum(N4_COUNTS),
            "N6_raw_columns_each_implementation": sum(N6_COUNTS),
            "full47_forward_dual_agreement": True,
        }
    result = {
        "schema": "p06-grade8-h7-two-other-inputs-four-clean-necessary-binder-v1",
        "passed": True,
        "source_channels": 47,
        "N0_screened_output_counts": {"2": 108, "54817": 288},
        "N0_clean_output_counts": n0_clean_counts,
        "selected_rows": [[state, output] for state, output in SELECTED],
        "branches": clean_branches,
        "selected_necessary_source_dimension": 5,
        "correction_receipts": correction_receipts,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, Path(__file__))},
        "scope": "Four selected exact h7 rows for the homogeneous strict regular-G4 grade-eight source, added to the previously certified rank-38 conditions. Each row has full-47 forward/dual agreement and complete N0, N2, independently complete N4 and independently complete N6 ambient-zero checks. Rank 42 leaves five source dimensions. This is not the complete h7 selector, a full parent-class exclusion, off-shell construction or irreducibility theorem.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), clean_branches["plus"]["rank_gaining_clean_rows"], flush=True)


if __name__ == "__main__":
    main()
