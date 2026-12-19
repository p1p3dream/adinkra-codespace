#!/usr/bin/env python3
"""Independent direct-span obstruction for the bounded three-form auxiliary family."""

from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "results/direct_splitting_p04_aux165_composition_20261031/receipt.json"
QUOT = ROOT / "docs/11d-offshell-work/P04/charge-channels-20261030/final-degree1-quotient.json"
REDUCED = ROOT / "docs/11d-offshell-work/P04/charge-channels-20261030/frozen-defect-multiplicity.json"
OUT = ROOT / "results/direct_splitting_p04_aux165_composition_20261031/independent_audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(columns: list[list[Fraction]], prime: int) -> int:
    basis: dict[int, list[int]] = {}
    for source in columns:
        vector = [int(x.numerator * pow(x.denominator, -1, prime)) % prime for x in source]
        while any(vector):
            pivot = next(i for i, value in enumerate(vector) if value)
            prior = basis.get(pivot)
            if prior is None:
                inverse = pow(vector[pivot], -1, prime)
                basis[pivot] = [value * inverse % prime for value in vector]
                break
            factor = vector[pivot]
            vector = [(value - factor * old) % prime for value, old in zip(vector, prior)]
    return len(basis)


def rational_rank(columns: list[list[Fraction]]) -> int:
    basis: dict[int, list[Fraction]] = {}
    for source in columns:
        vector = source.copy()
        while any(vector):
            pivot = next(i for i, value in enumerate(vector) if value)
            prior = basis.get(pivot)
            if prior is None:
                inverse = 1 / vector[pivot]
                basis[pivot] = [value * inverse for value in vector]
                break
            factor = vector[pivot]
            vector = [value - factor * old for value, old in zip(vector, prior)]
    return len(basis)


def main() -> None:
    source = json.loads(SOURCE.read_text())
    quotient = json.loads(QUOT.read_text())
    reduced = json.loads(REDUCED.read_text())
    assert source["passed"] and not source["frozen_class_in_linear_composition_span"]
    assert source["coordinate_variance"] == {
        "X0_input_vector_metric": 1,
        "X1_input_vector_metric": 0,
        "extra_charge_form_metric": 0,
        "output_vector_and_aux_form_metric": True,
    }
    assert sum(group["holdout_rows"] for group in source["groups"]) == 1500
    assert all(group["holdout_mismatches"] == 0 for group in source["groups"])
    candidates = [[Fraction(0) for _ in range(37)] for _ in range(12)]
    gauge: list[list[Fraction]] = []
    frozen = [Fraction(0) for _ in range(37)]
    offset = 0
    for computed, group, prior in zip(source["groups"], quotient["groups"], reduced["groups"]):
        width = group["unrestricted_hom_dimension"]
        assert width == computed["unrestricted_dimension"]
        assert computed["charge_form_degree"] == group["charge_form_degree"] == prior["charge_form_degree"]
        for j in range(12):
            candidates[j][offset:offset + width] = [Fraction(x) for x in computed["candidate_coordinates"][j]]
        kernel = [[Fraction(x) for x in row] for row in group["kernel_basis_in_37_map_coordinates"]]
        frozen_coordinates = [Fraction(int(x), 32) for x in group["frozen_numerator_kernel_coordinates"]]
        frozen[offset:offset + width] = [sum(frozen_coordinates[i] * kernel[i][c]
                                               for i in range(len(kernel))) for c in range(width)]
        for key in ("gauge_left_coordinates", "gauge_right_coordinates"):
            vector = [Fraction(0) for _ in range(37)]
            vector[offset:offset + width] = [Fraction(x) for x in prior[key]]
            gauge.append(vector)
        offset += width
    assert offset == 37 and len(gauge) == 6
    order_witness = [[Fraction(x) for x in row["values"]]
                     for row in source["return_clifford_order_minor_rows"]]
    checks = {}
    for prime in (65521, 65519, 65537):
        checks[str(prime)] = {
            "return_order_rank": rank(order_witness, prime),
            "candidate_rank": rank(candidates, prime),
            "gauge_rank": rank(gauge, prime),
            "candidate_plus_gauge_rank": rank(candidates + gauge, prime),
            "with_frozen_rank": rank(candidates + gauge + [frozen], prime),
        }
        assert checks[str(prime)] == {
            "return_order_rank": 5,
            "candidate_rank": 10,
            "gauge_rank": 6,
            "candidate_plus_gauge_rank": 14,
            "with_frozen_rank": 15,
        }
    exact_before = rational_rank(candidates + gauge)
    exact_after = rational_rank(candidates + gauge + [frozen])
    assert (exact_before, exact_after) == (14, 15)
    projected = [[Fraction(x) for x in row] for row in source["projected_20_coordinate_basis"]]
    assert all(row[0] + row[1] == 0 for row in projected)
    frozen_quotient = [Fraction(int(x), 32) for group in quotient["groups"]
                       for x in group["frozen_numerator_quotient_coordinates"]]
    assert len(frozen_quotient) == 20
    assert frozen_quotient[0] + frozen_quotient[1] == Fraction(-405, 16)
    # The direct 37-coordinate test is stronger than recomputing a selected
    # 20-coordinate basis: if frozen were cancellable, its representative
    # would belong to the candidate-plus-gauge span.
    receipt = {
        "schema": "p04-aux165-direct-span-independent-audit-v1",
        "passed": True,
        "scope": "Conditional on the saved 1500-row Hom reconstruction and complete 2-by-5 Lorentz Hom inventory, one free Lambda3(V)165 auxiliary with X degree0 and Y degree1 cannot cancel the frozen P04 defect. No broader auxiliary no-go.",
        "exact_ambient_coordinate_dimension": 37,
        "modular_rank_checks": checks,
        "exact_candidate_plus_gauge_rank": exact_before,
        "exact_rank_with_frozen": exact_after,
        "quotient_left_null_first_two_coordinates": [1, 1],
        "left_null_on_frozen": "-405/16",
        "frozen_outside_candidate_plus_gauge_span": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (SOURCE, QUOT, REDUCED)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
