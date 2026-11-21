#!/usr/bin/env python3
"""Exact small minors showing the raw W320 source orders span each Hom type."""

import hashlib
import itertools
import json
from fractions import Fraction
from pathlib import Path

from direct_splitting_p04_w320_projected_gauge_rank_search import (
    projected, raw_source, source_labels,
)
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
OUT = BASE / "w320_mixed_raw69_hom_span_v1.json"
INVENTORY = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion_rep_independent_audit.json"
LABELS = source_labels()
WITNESSES = {
    "form1": [("direct", 0, 0, 17), ("direct", 1, 0, 17)],
    "form2": [("direct", 0, 0, 0), ("direct", 0, 0, 32),
              ("direct", 10, 0, 31)],
    "form3": [("direct", 0, 0, 14), ("direct", 0, 0, 46),
              ("direct", 45, 0, 16)],
    "hook1": [("gauge", 0, 0, 0, 0), ("gauge", 0, 0, 0, 32)],
    "hook2": [("gauge", 0, 0, 0, 0), ("gauge", 0, 0, 0, 32),
              ("gauge", 0, 0, 0, 95)],
    "hook3": [("gauge", 0, 0, 1, 1), ("gauge", 0, 0, 1, 33),
              ("gauge", 0, 0, 1, 94)],
}
EXPECTED = {"form1": 2, "form2": 3, "form3": 3,
            "hook1": 2, "hook2": 3, "hook3": 3}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank_and_pivots(rows, prime=None):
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
                            else value * inverse % prime for value in row]
    return len(basis), sorted(basis)


def determinant(matrix):
    n = len(matrix)
    total = 0
    for permutation in itertools.permutations(range(n)):
        inversions = sum(permutation[i] > permutation[j]
                         for i in range(n) for j in range(i + 1, n))
        term = -1 if inversions % 2 else 1
        for i in range(n):
            term *= matrix[i][permutation[i]]
        total += term
    return total


def witness_row(name, descriptor, orders):
    if descriptor[0] == "direct":
        _, index, charge, coordinate = descriptor
        row = []
        for order in orders:
            raw = [0] * 352
            gate.accumulate_y(raw, name, index, order, charge, 1)
            row.append(projected(raw)[coordinate])
        return row
    _, charge, old_charge, gauge_spinor, coordinate = descriptor
    return [projected(raw_source((name, 0, q),
                                 charge, old_charge, gauge_spinor))[coordinate]
            for q in range(len(orders))]


def main():
    assert not OUT.exists()
    inventory = json.loads(INVENTORY.read_text())
    assert inventory["passed"] and len(LABELS) == 69
    rows = {}
    for name in EXPECTED:
        target = {"form1": "form11", "form2": "form55",
                  "form3": "form165"}.get(name, name)
        assert inventory["Hom_rows"][target]["momentum_linear_Hom"][
            "gamma_traceless_vector_spinor320"] == EXPECTED[name]
        orders = (gate.FORM_ORDERS if name.startswith("form") else
                  gate.H1_ORDERS if name == "hook1" else gate.HOOK_ORDERS)
        assert len([label for label in LABELS if label[0] == name and label[1] == 0]) == len(orders)
        matrix = [witness_row(name, witness, orders)
                  for witness in WITNESSES[name]]
        exact_rank, pivots = rank_and_pivots(matrix)
        assert exact_rank == EXPECTED[name] == len(matrix)
        prime_ranks = {str(prime): rank_and_pivots(matrix, prime)[0]
                       for prime in (1000000007, 1000000009)}
        assert all(value == exact_rank for value in prime_ranks.values())
        minor = determinant([[row[q] for q in pivots] for row in matrix])
        assert minor != 0
        rows[name] = {
            "Hom_dimension": EXPECTED[name],
            "raw_orders": len(orders),
            "witness_descriptors": [list(item) for item in WITNESSES[name]],
            "witness_rows": matrix,
            "exact_rank": exact_rank,
            "pivot_columns": pivots,
            "exact_minor": minor,
            "two_prime_ranks": prime_ranks,
        }
    unit = [0] * 352
    unit[0] = 1
    assert any(projected(unit))
    assert inventory["Hom_rows"]["scalar1"]["momentum_linear_Hom"][
        "gamma_traceless_vector_spinor320"] == 1
    assert 1 + 2 * (2 + 3 + 3) + 2 + 3 + 3 == 25
    result = {
        "schema": "direct-p04-w320-mixed-raw69-hom-span-v1",
        "passed": True,
        "raw_degree_one_source_orders": 69,
        "total_equivariant_source_Hom_dimension_across_auxiliary_copies": 25,
        "per_type_span_minors": rows,
        "scalar_one_channel_nonzero": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (INVENTORY, Path(gate.__file__),
                                      Path(__file__))},
        "scope": "Small exact nonzero minors on irreducible form inputs and actual projected-hook X0 images show that each raw Clifford-order family reaches its B5 Hom upper bound. With the typed Clifford covariance of these raw maps, the 69-order source envelope contains every degree-one Lorentz-equivariant auxiliary-to-W320 map in the specified auxiliary representation. This does not classify derivative-mixing across degrees or altered field content.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), {name: item["exact_minor"] for name, item in rows.items()})


if __name__ == "__main__":
    main()
