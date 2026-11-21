#!/usr/bin/env python3
"""Certify three short N0-null combinations for remaining primitive h3 directions."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade8_h1_n0_type768_literal_independent_v1 import exact_rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MATRIX = BASE / "actual-image-curvature-fourform-grade8-h3-input0-n0-full-response-matrix-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade8-h3-three-primitive-n0-circuits-v1.json"
CIRCUITS = (
    ((43607, 1), (26987, 1), (26942, "-1/2"), (15422, -1), (49982, -1)),
    ((50027, 1), (26987, -1), (49982, 1), (15422, -2)),
    ((27047, 1), (26987, -4), (27035, 1), (26942, 1)),
)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    matrix = json.loads(MATRIX.read_text())
    assert matrix["passed"]
    states = matrix["output_states"]
    ambient = [[Fraction(x) for x in row] for row in matrix["N0_real_columns"]]
    sources = [[Fraction(x) for x in row] for row in matrix["source_rows"]]
    assert len(ambient) == 48 and len(sources) == 8
    source_responses = []
    for circuit in CIRCUITS:
        terms = [(states.index(state), Fraction(coefficient)) for state, coefficient in circuit]
        assert len(terms) == len(circuit)
        assert all(sum(coefficient * row[index] for index, coefficient in terms) == 0
                   for row in ambient)
        source_responses.append([
            sum(coefficient * row[index] for index, coefficient in terms)
            for row in sources
        ])
    literal_rows = []
    for state in (10646, 38507):
        index = states.index(state)
        assert all(row[index] == 0 for row in ambient)
        literal_rows.append([row[index] for row in sources])
    primitive_rows = [row[:5] for row in literal_rows + source_responses]
    assert exact_rank(primitive_rows) == 5
    result = {
        "schema": "p06-grade8-h3-three-primitive-n0-circuits-v1",
        "passed": True,
        "literal_rows": [10646, 38507],
        "circuits": [[[state, str(Fraction(coefficient))] for state, coefficient in circuit]
                     for circuit in CIRCUITS],
        "circuit_support_union": sorted({state for circuit in CIRCUITS
                                         for state, _ in circuit}),
        "circuit_N0_real_columns_checked": 48,
        "primitive_source_responses": [[str(x) for x in row] for row in primitive_rows],
        "primitive_source_exact_rank": 5,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (MATRIX, Path(__file__))},
        "scope": "Three exact N0-null source combinations complete the primitive h3 rank on input zero. N2 correction is not checked; no further selector reduction follows yet.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), result["circuit_support_union"], result["primitive_source_exact_rank"])


if __name__ == "__main__":
    main()
