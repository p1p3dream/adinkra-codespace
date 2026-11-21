#!/usr/bin/env python3
"""Exact representation and grade gate for a quadratic metric bridge."""

from itertools import combinations_with_replacement
from pathlib import Path
import hashlib
import json
import re
import struct

ROOT = Path(__file__).resolve().parents[2]
FIXTURE = ROOT / "src/eleven_dimensional_prepotential.rs"
IMAGE = ROOT / "docs/11d-offshell-work/P06/actual-two-constraint-rank120-image-screen.json"
OUT = ROOT / "docs/11d-offshell-work/P06/degree2-metric-target-gate.json"


def hook_dimension(partition, dimension):
    result_numerator = 1
    result_denominator = 1
    for row, length in enumerate(partition):
        for column in range(length):
            arm = length - column - 1
            leg = sum(other > column for other in partition[row + 1:])
            result_numerator *= dimension + column - row
            result_denominator *= arm + leg + 1
    assert result_numerator % result_denominator == 0
    return result_numerator // result_denominator


def inventory_at_level(source, level):
    match = re.search(r"const LOWER_LEVEL_FIXTURES: \[&str; 17\] = \[(.*?)\];", source, re.S)
    assert match
    entries = re.findall(r'"([^"]*)"', match.group(1))
    assert len(entries) == 17
    terms = {}
    for item in entries[min(level, 32 - level)].split():
        if "*" in item:
            multiplicity, label = item.split("*", 1)
            multiplicity = int(multiplicity)
        else:
            label, multiplicity = item, 1
        terms[label] = terms.get(label, 0) + multiplicity
    return terms


def exact_symbol_rank(columns, prime):
    pivots = {}
    for column in columns:
        vector = {row: value % prime for row, value in column.items()}
        while vector:
            row = min(vector)
            if row not in pivots:
                inverse = pow(vector[row], -1, prime)
                pivots[row] = {key: value * inverse % prime for key, value in vector.items()}
                break
            coefficient = vector[row]
            for key, value in pivots[row].items():
                changed = (vector.get(key, 0) - coefficient * value) % prime
                if changed:
                    vector[key] = changed
                else:
                    vector.pop(key, None)
    return len(pivots)


def main():
    source = FIXTURE.read_text()
    theta22 = inventory_at_level(source, 22)
    assert theta22.get("00000") == 1
    assert theta22.get("02000") == 1
    assert theta22.get("40000") == 1
    assert theta22.get("20000", 0) == 0
    dimensions = {
        "sym4": hook_dimension((4,), 11),
        "hook31": hook_dimension((3, 1), 11),
        "riemann22": hook_dimension((2, 2), 11),
    }
    assert dimensions == {"sym4": 1001, "hook31": 2145, "riemann22": 1210}
    assert sum(dimensions.values()) == 66 * 66
    assert dimensions["riemann22"] == 1144 + 65 + 1
    assert 1144 == (11 + 2) * (11 + 1) * 11 * (11 - 3) // 12
    assert 65 == 11 * 12 // 2 - 1
    pairs = list(combinations_with_replacement(range(11), 2))
    triples = list(combinations_with_replacement(range(11), 3))
    triple_index = {triple: index for index, triple in enumerate(triples)}
    symbol_columns = []
    symbol_digest = hashlib.sha256()
    for a, b in pairs:
        for c, d in pairs:
            column = {}
            for gauge_momentum, gauge_parameter in ((c, d), (d, c)):
                row = gauge_parameter * len(triples) + triple_index[tuple(sorted((a, b, gauge_momentum)))]
                column[row] = column.get(row, 0) + 1
            symbol_columns.append(column)
            symbol_digest.update(struct.pack("<H", len(column)))
            for row, value in sorted(column.items()):
                symbol_digest.update(struct.pack("<IH", row, value))
    assert len(symbol_columns) == 4356
    assert sum(len(column) for column in symbol_columns) == 7986
    symbol_ranks = {str(prime): exact_symbol_rank(symbol_columns, prime) for prime in (65521, 65519)}
    assert symbol_ranks == {"65521": 3146, "65519": 3146}
    assert len(symbol_columns) - 3146 == 1210
    image = json.loads(IMAGE.read_text())
    assert image["size_gate_pass"] is True
    receipt = {
        "schema": "offshell11-p06-degree2-metric-target-gate-v1",
        "source": "full metric Sym^2 V, polynomial momentum degree 2, universal linearized Riemann curvature",
        "unrestricted_gl11_decomposition": {
            "[4]": dimensions["sym4"],
            "[3,1]": dimensions["hook31"],
            "[2,2]": dimensions["riemann22"],
            "total": 4356,
        },
        "complete_gauge_invariant_symbol_module": {
            "gl11_young_shape": "[2,2]",
            "dimension": 1210,
            "spin11_irreps": [
                {"label": "02000", "name": "Weyl", "dimension": 1144},
                {"label": "20000", "name": "traceless Ricci", "dimension": 65},
                {"label": "00000", "name": "scalar curvature", "dimension": 1},
            ],
        },
        "degree_two_gauge_descent_matrix": {
            "rows": 3146,
            "columns": 4356,
            "nonzero_integer_entries": 7986,
            "column_sparse_sha256": symbol_digest.hexdigest(),
            "ranks_mod_primes": symbol_ranks,
            "exact_rational_kernel_dimension": 1210,
        },
        "ordinary_scalar_theta22_ambient_multiplicities": {
            label: theta22.get(label, 0)
            for label in ("02000", "20000", "00000", "40000")
        },
        "theta22_abstract_gauge_invariant_hom_dimension": 2,
        "theta22_abstract_channels": ["Weyl 02000", "scalar curvature 00000"],
        "theta22_excluded_channel": "traceless Ricci 20000 absent from ambient fixture",
        "doubled_grading": {
            "momentum_degree_two": 4,
            "theta22_degree": -22,
            "source_term_degree_relative_to_metric": -18,
            "Fhat120_operator_degree": 32,
            "image_degree_if_factored_through_Fhat120": 14,
        },
        "rank120_image_grade14_multiplicities": "not certified",
        "rank120_image_grade14_clebsch_maps": "not exported",
        "raw_weyl_theta22_source_embedding": "historical coefficient-variance join failed; do not promote",
        "corrected_source_formal_label_bridge": "sealed, but no normalized Weyl map into the rank120 image at image degree 14 is exported",
        "physical_socle_retention": "not implied by an ambient theta22 representation; unrestricted metric polynomial-source retention has a separate negative theorem",
        "fixture_sha256": hashlib.sha256(FIXTURE.read_bytes()).hexdigest(),
        "image_size_receipt_sha256": hashlib.sha256(IMAGE.read_bytes()).hexdigest(),
        "boundary": "Complete abstract degree-two metric curvature channels and ordinary-scalar theta22 ambient screen only. Neither image membership in I_sigma nor a normalized old-component bridge is constructed.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(OUT)
    print(json.dumps({
        "gauge_invariant_source_irreps": receipt["complete_gauge_invariant_symbol_module"],
        "theta22_channels": receipt["theta22_abstract_channels"],
        "image_grade14": receipt["rank120_image_grade14_multiplicities"],
    }, indent=2))


if __name__ == "__main__":
    main()
