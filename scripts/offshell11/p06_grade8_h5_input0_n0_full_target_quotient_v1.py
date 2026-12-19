#!/usr/bin/env python3
"""Exact N0-only quotient of the twelve first-height-five source rows."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade8_h1_n0_type768_literal_independent_v1 import exact_rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MATRIX = BASE / "actual-image-curvature-fourform-grade8-h5-input0-n0-full-response-matrix-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade8-h5-input0-n0-full-target-quotient-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    data = json.loads(MATRIX.read_text())
    assert data["passed"]
    ambient = [[Fraction(x) for x in row] for row in data["N0_real_columns"]]
    sources = [[Fraction(x) for x in row] for row in data["source_rows"]]
    assert len(ambient) == 48 and len(sources) == 12
    states = data["output_states"]
    assert len(states) == 160
    ambient_rank = exact_rank(ambient)
    joint_rank = exact_rank(ambient + sources)
    assert ambient_rank == 24 and joint_rank == 36
    literal = []
    literal_sources = []
    for index, state in enumerate(states):
        if all(row[index] == row[len(states) + index] == 0 for row in ambient):
            literal.append(state)
            literal_sources.append([row[index] for row in sources])
    assert exact_rank(literal_sources) == 5
    result = {
        "schema": "p06-grade8-h5-input0-n0-full-target-quotient-v1",
        "passed": True,
        "literal_input": 0,
        "output_state_count": len(states),
        "N0_real_columns": len(ambient),
        "N0_exact_rank": ambient_rank,
        "N0_plus_twelve_source_exact_rank": joint_rank,
        "N0_zero_literal_outputs": literal,
        "N0_zero_literal_source_rank": 5,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (MATRIX, Path(__file__))},
        "scope": "Exact N0-only quotient of all input-zero first-h5 source outputs. N4 and N2 corrections and C_sigma are omitted, so this is not a selector certificate for the twelve directions.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), ambient_rank, joint_rank, len(literal))


if __name__ == "__main__":
    main()
