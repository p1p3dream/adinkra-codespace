#!/usr/bin/env python3
"""Independent exact arithmetic audit of the 12-row mixed W320 separator."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
PRODUCER = BASE / "w320_mixed_joint_raw87_separator_v1.json"
OUT = BASE / "w320_mixed_joint_raw87_separator_independent_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(rows, prime=None):
    basis = {}
    for original in rows:
        row = ([Fraction(value) for value in original] if prime is None
               else [value % prime for value in original])
        for pivot in sorted(basis):
            if row[pivot]:
                factor = row[pivot]
                row = [(value - factor * saved) if prime is None
                       else (value - factor * saved) % prime
                       for value, saved in zip(row, basis[pivot])]
        pivot = next((i for i, value in enumerate(row) if value), None)
        if pivot is not None:
            inverse = (1 / row[pivot] if prime is None
                       else pow(row[pivot], -1, prime))
            basis[pivot] = [(value * inverse) if prime is None
                            else (value * inverse) % prime for value in row]
    return len(basis)


def main():
    assert not OUT.exists()
    producer = json.loads(PRODUCER.read_text())
    assert producer["passed"] and producer["linear_outer_envelope_columns"] == 87
    dual = [(key, 44 * Fraction(value))
            for key, value in producer["exact_separator"]]
    assert all(value.denominator == 1 for _, value in dual)
    dual = [(key, int(value)) for key, value in dual]
    assert len(dual) == 12
    rows = [producer["separator_input_rows"][key] for key, _ in dual]
    assert all(len(row) == 88 for row in rows)
    source_residual = [
        sum(value * row[column] for (_, value), row in zip(dual, rows))
        for column in range(87)
    ]
    rhs_residual = sum(value * row[87] for (_, value), row in zip(dual, rows))
    assert source_residual == [0] * 87
    assert rhs_residual == -5488560
    assert Fraction(rhs_residual, 44) == Fraction(
        producer["exact_separator_on_rhs"])
    exact_ranks = [rank([row[:87] for row in rows]), rank(rows)]
    assert exact_ranks == [11, 12]
    prime_ranks = {}
    for prime in (1000000007, 1000000009, 65521):
        got = [rank([row[:87] for row in rows], prime),
               rank(rows, prime)]
        assert got == [11, 12]
        prime_ranks[str(prime)] = got
    mutated = [row.copy() for row in rows]
    mutated[0][0] += 1
    assert sum(value * row[0] for (_, value), row in zip(dual, mutated)) == 44
    result = {
        "schema": "direct-p04-w320-mixed-joint-raw87-separator-independent-v1",
        "passed": True,
        "source_channels": 87,
        "selected_rows": 12,
        "integer_separator": [[key, value] for key, value in dual],
        "separator_on_all_source_columns_zero": True,
        "integer_separator_on_rhs": rhs_residual,
        "exact_source_and_augmented_ranks": exact_ranks,
        "three_prime_source_and_augmented_ranks": prime_ranks,
        "one_cell_mutation_detected": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (PRODUCER, Path(__file__))},
        "scope": "Independent arithmetic and rowspace audit of the 12 saved selected physical rows. This does not independently reconstruct the gamma/hook/gauge source tensors.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), exact_ranks, rhs_residual)


if __name__ == "__main__":
    main()
