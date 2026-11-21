#!/usr/bin/env python3
"""Select a compact modular minor for the full input-zero N0/source quotient."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MATRIX = BASE / "actual-image-curvature-fourform-grade8-h3-input0-n0-full-response-matrix-v1.json"
RANK = BASE / "actual-image-curvature-fourform-grade8-h3-input0-n0-full-target-quotient-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade8-h3-input0-n0-compact-rank-witness-v1.json"
PRIMES = (1000003, 1000033)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def mod(value, prime):
    x = Fraction(value)
    return x.numerator % prime * pow(x.denominator % prime, -1, prime) % prime


def reduce_column(column, pivots, prime):
    out = list(column)
    for index, pivot in pivots.items():
        scale = out[index]
        if scale:
            out = [(x - scale * y) % prime for x, y in zip(out, pivot)]
    for index, value in enumerate(out):
        if value:
            inverse = pow(value, -1, prime)
            return index, [(x * inverse) % prime for x in out]
    return None, None


def main():
    assert not OUT.exists()
    matrix, rank = [json.loads(path.read_text()) for path in (MATRIX, RANK)]
    assert matrix["passed"] and rank["passed"]
    assert rank["N0_exact_rank"] == 48
    assert rank["N0_plus_eight_source_exact_rank"] == 56
    states = matrix["output_states"]
    rows = matrix["N0_real_columns"] + matrix["source_rows"]
    assert len(rows) == 56 and all(len(row) == 2 * len(states) for row in rows)
    # First try literal outputs already certified correction-clean, then sweep all states.
    preferred = [296, 872, 920, 10646, 38507]
    order = [states.index(state) for state in preferred]
    order += [i for i in range(len(states)) if i not in order]
    prime = PRIMES[0]
    pivots = {}
    selected = []
    for state_index in order:
        for component, coordinate in (("real", state_index),
                                      ("imag", len(states) + state_index)):
            column = [mod(row[coordinate], prime) for row in rows]
            pivot_index, pivot = reduce_column(column, pivots, prime)
            if pivot is None:
                continue
            pivots[pivot_index] = pivot
            selected.append((states[state_index], component, coordinate))
            if len(selected) == 56:
                break
        if len(selected) == 56:
            break
    assert len(selected) == 56
    checks = {}
    for prime in PRIMES:
        pivots = {}
        for _, _, coordinate in selected:
            column = [mod(row[coordinate], prime) for row in rows]
            index, pivot = reduce_column(column, pivots, prime)
            assert pivot is not None
            pivots[index] = pivot
        assert len(pivots) == 56
        checks[str(prime)] = {"joint_rank_on_selected_coordinates": 56,
                              "pivot_rows": sorted(pivots)}
    result = {
        "schema": "p06-grade8-h3-input0-n0-compact-rank-witness-v1",
        "passed": True,
        "selected_coordinates": [[state, component] for state, component, _ in selected],
        "selected_state_count": len({state for state, _, _ in selected}),
        "selected_coordinate_count": 56,
        "modular_checks": checks,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (MATRIX, RANK, Path(__file__))},
        "scope": "A 56-coordinate nonzero modular minor witnesses all eight raw h3 directions independent modulo N0 on input zero. N2 correction and C_sigma are not included; this is not a selector certificate.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), result["selected_state_count"], len(selected))


if __name__ == "__main__":
    main()
