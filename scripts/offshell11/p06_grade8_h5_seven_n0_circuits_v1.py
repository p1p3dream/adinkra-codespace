#!/usr/bin/env python3
"""Certify seven short N0-null circuits completing the first-h5 raw source rank."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade8_h1_n0_type768_literal_independent_v1 import exact_rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MATRIX = BASE / "actual-image-curvature-fourform-grade8-h5-input0-n0-full-response-matrix-v1.json"
QUOTIENT = BASE / "actual-image-curvature-fourform-grade8-h5-input0-n0-full-target-quotient-v1.json"
FIVE = BASE / "actual-image-curvature-fourform-grade8-h5-five-row-necessary-binder-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade8-h5-seven-n0-circuits-v1.json"
LITERAL = (296, 872, 10646, 386, 32771)
CIRCUITS = (
    ((10556, 1), (10601, -1), (33596, 1), (33731, -2)),
    ((49451, 1), (33731, -1), (5738, "-1/2"), (33596, -1)),
    ((37931, 1), (10601, 4), (33596, 4), (5738, 1)),
    ((17258, 1), (10601, -1), (33596, -2), (33731, -1), (5738, "-1/2")),
    ((34403, 1), (10601, 4), (9881, 4), (5738, 1)),
    ((21131, 1), (9881, 1), (33641, "1/2"), (33731, 1)),
    ((5801, 1), (10601, 4), (33641, -1), (5738, 1)),
)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    matrix, quotient, five = [json.loads(path.read_text())
                              for path in (MATRIX, QUOTIENT, FIVE)]
    assert matrix["passed"] and quotient["passed"] and five["passed"]
    assert five["selected_necessary_source_dimensions_after_h3"][-1] == 30
    assert quotient["N0_exact_rank"] == 24 and quotient["N0_plus_twelve_source_exact_rank"] == 36
    states = matrix["output_states"]
    ambient = [[Fraction(x) for x in row] for row in matrix["N0_real_columns"]]
    sources = [[Fraction(x) for x in row] for row in matrix["source_rows"]]
    assert len(ambient) == 48 and len(sources) == 12
    source_rows = []
    for output in LITERAL:
        index = states.index(output)
        assert all(row[index] == row[len(states) + index] == 0 for row in ambient)
        source_rows.append([row[index] for row in sources])
    assert exact_rank(source_rows) == 5
    circuit_responses = []
    for circuit in CIRCUITS:
        terms = [(states.index(output), Fraction(coefficient))
                 for output, coefficient in circuit]
        assert all(sum(coefficient * row[index] for index, coefficient in terms) == 0
                   for row in ambient)
        response = [sum(coefficient * row[index] for index, coefficient in terms)
                    for row in sources]
        source_rows.append(response)
        circuit_responses.append(response)
    assert exact_rank(source_rows) == 12
    result = {
        "schema": "p06-grade8-h5-seven-n0-circuits-v1",
        "passed": True,
        "literal_rows": list(LITERAL),
        "circuits": [[[output, str(Fraction(coefficient))]
                      for output, coefficient in circuit] for circuit in CIRCUITS],
        "circuit_support_union": sorted({output for circuit in CIRCUITS
                                         for output, _ in circuit}),
        "N0_real_columns_checked_per_circuit": 48,
        "source_responses": [[str(x) for x in row] for row in circuit_responses],
        "joint_first_h5_source_exact_rank": 12,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (MATRIX, QUOTIENT, FIVE, Path(__file__))},
        "scope": "Seven short exact N0-null row combinations complete the first-h5 source rank with five literal rows. N2 and N4 corrections remain untested on the circuits; no further selector reduction follows yet.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(result["circuit_support_union"]), exact_rank(source_rows))


if __name__ == "__main__":
    main()
