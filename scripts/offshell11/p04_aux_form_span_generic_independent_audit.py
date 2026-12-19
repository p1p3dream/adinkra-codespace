#!/usr/bin/env python3
"""Independent ambient-rank audit of bounded P04 form auxiliary screens."""

from __future__ import annotations

import hashlib
import json
import sys
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement
from math import comb
from pathlib import Path

import count_p04_invariant_channels as chars

ROOT = Path(__file__).resolve().parents[2]
QUOT = ROOT / "docs/11d-offshell-work/P04/charge-channels-20261030/final-degree1-quotient.json"
REDUCED = ROOT / "docs/11d-offshell-work/P04/charge-channels-20261030/frozen-defect-multiplicity.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(columns: list[list[Fraction]], prime: int | None = None) -> int:
    basis = {}
    for column in columns:
        if prime is None:
            v = column.copy()
            one = Fraction(1)
        else:
            v = [int(x.numerator * pow(x.denominator, -1, prime)) % prime for x in column]
            one = 1
        while any(v):
            pivot = next(i for i, value in enumerate(v) if value)
            old = basis.get(pivot)
            if old is None:
                inverse = one / v[pivot] if prime is None else pow(v[pivot], -1, prime)
                basis[pivot] = [x * inverse if prime is None else x * inverse % prime for x in v]
                break
            factor = v[pivot]
            v = [x - factor * y if prime is None else (x - factor * y) % prime
                 for x, y in zip(v, old)]
    return len(basis)


def main(kind: str) -> None:
    if kind == "65":
        source = ROOT / "results/direct_splitting_p04_aux65_composition_20261031/receipt.json"
        representation = Counter(chars.add(a, b) for a, b in
                                 combinations_with_replacement(chars.VECTOR_WEIGHTS, 2))
        representation[chars.ZERO] -= 1
        expected_dimension = 65
        form_degree = None
    else:
        r = int(kind)
        assert 0 <= r <= 5
        source = ROOT / f"results/direct_splitting_p04_aux_form{r}_composition_20261031/receipt.json"
        representation = chars.exterior(r)
        expected_dimension = comb(11, r)
        form_degree = r
    out = source.with_name("independent_span_audit.json")
    screen = json.loads(source.read_text())
    quotient = json.loads(QUOT.read_text())
    reduced = json.loads(REDUCED.read_text())
    assert screen["passed"] and not screen["frozen_class_in_linear_composition_span"]
    ext = [chars.exterior(k) for k in range(6)]
    x_hom = sum(chars.invariant_dimension(chars.convolve(chars.convolve(representation, ext[1]), ext[k]))
                for k in range(6))
    y_base = chars.convolve(chars.convolve(representation, ext[1]), ext[1])
    y_hom = sum(chars.invariant_dimension(chars.convolve(y_base, ext[k])) for k in range(6))
    assert (x_hom, y_hom) == (screen["source_hom_dimension"], screen["return_hom_dimension"])
    order_minor = [[Fraction(x) for x in row["values"]]
                   for row in screen["return_clifford_order_minor_rows"]]
    assert len(order_minor) == y_hom
    assert rank(order_minor) == y_hom == screen["return_clifford_order_exact_minor_rank"]
    assert sum(group["holdout_rows"] for group in screen["groups"]) == 1500
    assert all(group["holdout_mismatches"] == 0 for group in screen["groups"])
    count = screen["candidate_compositions"]
    candidates = [[Fraction(0) for _ in range(37)] for _ in range(count)]
    gauge = []
    frozen = [Fraction(0) for _ in range(37)]
    offset = 0
    for group, qgroup, oldgroup in zip(screen["groups"], quotient["groups"], reduced["groups"]):
        width = group["unrestricted_dimension"]
        assert width == qgroup["unrestricted_hom_dimension"]
        assert group["charge_form_degree"] == qgroup["charge_form_degree"] == oldgroup["charge_form_degree"]
        assert len(group["candidate_coordinates"]) == count
        for j, row in enumerate(group["candidate_coordinates"]):
            assert len(row) == width
            candidates[j][offset:offset + width] = [Fraction(value) for value in row]
        kernel = [[Fraction(x) for x in row] for row in qgroup["kernel_basis_in_37_map_coordinates"]]
        coords = [Fraction(int(x), 32) for x in qgroup["frozen_numerator_kernel_coordinates"]]
        frozen[offset:offset + width] = [sum(coords[i] * kernel[i][j] for i in range(len(kernel)))
                                          for j in range(width)]
        for key in ("gauge_left_coordinates", "gauge_right_coordinates"):
            vector = [Fraction(0) for _ in range(37)]
            vector[offset:offset + width] = [Fraction(x) for x in oldgroup[key]]
            gauge.append(vector)
        offset += width
    assert offset == 37 and len(gauge) == 6
    frozen_quotient = [Fraction(int(x), 32) for group in quotient["groups"]
                       for x in group["frozen_numerator_quotient_coordinates"]]
    projected = [[Fraction(x) for x in row] for row in screen["projected_20_coordinate_basis"]]
    assert len(frozen_quotient) == 20
    assert all(len(v) == 20 for v in projected)
    witness = [Fraction(x) for x in screen["primitive_20_coordinate_left_null_witness"]]
    assert len(witness) == 20
    assert all(sum(a * b for a, b in zip(witness, row)) == 0 for row in projected)
    witness_value = sum(a * b for a, b in zip(witness, frozen_quotient))
    assert witness_value == Fraction(screen["left_null_witness_on_frozen_class"])
    assert witness_value != 0
    assert all(row[0] + row[1] == 0 for row in projected)
    assert frozen_quotient[0] + frozen_quotient[1] == Fraction(-405, 16)
    exact = {
        "candidate_rank": rank(candidates),
        "gauge_rank": rank(gauge),
        "candidate_plus_gauge_rank": rank(candidates + gauge),
        "with_frozen_rank": rank(candidates + gauge + [frozen]),
        "projected_rank": rank(projected),
        "projected_with_frozen_rank": rank(projected + [frozen_quotient]),
    }
    assert exact["with_frozen_rank"] == exact["candidate_plus_gauge_rank"] + 1
    assert exact["projected_rank"] == screen["projected_20_coordinate_span_rank"]
    assert exact["projected_with_frozen_rank"] == screen["projected_rank_with_frozen_class"]
    modular = {str(p): {key: rank(columns, p) for key, columns in
                        (("candidate_plus_gauge_rank", candidates + gauge),
                         ("with_frozen_rank", candidates + gauge + [frozen]))}
               for p in (65521, 65519, 65537)}
    assert all(row["candidate_plus_gauge_rank"] == exact["candidate_plus_gauge_rank"] and
               row["with_frozen_rank"] == exact["with_frozen_rank"] for row in modular.values())
    receipt = {
        "schema": "p04-aux-form-span-generic-independent-audit-v1",
        "passed": True,
        "auxiliary_type": kind,
        "form_degree": form_degree,
        "auxiliary_dimension": screen.get("form_dimension", expected_dimension),
        "independent_character_Hom_dimensions": [x_hom, y_hom],
        "independent_return_order_minor_rank": rank(order_minor),
        "exact_ranks": exact,
        "three_prime_ranks": modular,
        "exact_separator_value": str(witness_value),
        "common_first_two_coordinate_separator": "-405/16",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (source, QUOT, REDUCED)},
        "scope": "Independent exact rank and character audit of the bounded form X0/Y1 composition screen, conditional on its complete Lorentz basis and separately required variance checks. No off-shell no-go.",
    }
    out.write_text(json.dumps(receipt, sort_keys=True, indent=2) + "\n")
    print(out)
    print(sha(out))


if __name__ == "__main__":
    assert len(sys.argv) == 2
    main(sys.argv[1])
