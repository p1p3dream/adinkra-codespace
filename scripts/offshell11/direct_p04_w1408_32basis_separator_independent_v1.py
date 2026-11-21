#!/usr/bin/env python3
"""Independent projected-source evaluation of the 32 W1408 Hom basis columns."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from direct_p04_w1408_a3_return_covariance_v1 import return_map
from direct_p04_w1408_full_raw648_separator_v1 import sparse_input
from direct_p04_w1408_raw_source_hom_span_v1 import source
from p04_new_fermion1408_threeform_curvature import return_form3

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SEPARATOR = BASE / "w1408_two_channel_eight_row_obstruction_v1.json"
PREFLIGHT = BASE / "w320_mixed_joint_selected_gauge_preflight_31744_v1.json"
SOURCE_SPAN = BASE / "w1408_raw_source_hom_span_v1.json"
RAW648 = BASE / "w1408_full_raw648_separator_v1.json"
OUT = BASE / "w1408_32basis_separator_independent_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def evaluate(name, terms, order, mode):
    total = Fraction(0)
    for index, source_charge, return_charge, weight in terms:
        image = source(name, [(index, 1)], source_charge, order)
        if mode == 0:
            value = -return_form3(image, return_charge).get((3, 4, 5), 0)
        else:
            target_mode = ("pair_gamma" if mode == 1
                           else "momentum_contraction")
            value = return_map(image, return_charge, 0,
                               target_mode).get((3, 4, 5), 0)
        total += weight * value
    return total


def main():
    assert not OUT.exists()
    separator = json.loads(SEPARATOR.read_text())
    preflight = json.loads(PREFLIGHT.read_text())
    span = json.loads(SOURCE_SPAN.read_text())
    raw = json.loads(RAW648.read_text())
    assert all(item["passed"] for item in (separator, preflight, span, raw))
    weights = [(key, Fraction(value)) for key, value in separator["separator"]]
    results = []
    for name in ("form1", "form2", "form3", "hook1", "hook2", "hook3"):
        copies = (0, 1) if name.startswith("form") else (0,)
        first = span["per_type_exact_minors"].get(f"{name}:degree1")
        constant = span["per_type_exact_minors"].get(f"{name}:degree0")
        assert first is not None
        for copy in copies:
            terms = sparse_input(name, copy, weights, preflight)
            for pivot in first["pivot_columns"]:
                order = tuple(first["raw_orders"][pivot])
                value = evaluate(name, terms, order, 0)
                assert value == 0, (name, copy, order, value)
                results.append([name, copy, 1, list(order), 0, str(value)])
            if constant is not None:
                assert len(constant["pivot_columns"]) == 1
                order = tuple(constant["raw_orders"][constant["pivot_columns"][0]])
                for mode in (1, 2):
                    value = evaluate(name, terms, order, mode)
                    assert value == 0, (name, copy, order, mode, value)
                    results.append([name, copy, 0, list(order), mode, str(value)])
    assert len(results) == 32
    mutated = [(key, weight + (1 if key == "seed:18" else 0))
               for key, weight in weights]
    mutation_witness = None
    for name in ("form2", "form3", "hook2", "hook3"):
        copies = (0, 1) if name.startswith("form") else (0,)
        first = span["per_type_exact_minors"][f"{name}:degree1"]
        for copy in copies:
            terms = sparse_input(name, copy, mutated, preflight)
            for pivot in first["pivot_columns"]:
                order = tuple(first["raw_orders"][pivot])
                value = evaluate(name, terms, order, 0)
                if value:
                    mutation_witness = [name, copy, list(order), str(value)]
                    break
            if mutation_witness:
                break
        if mutation_witness:
            break
    assert mutation_witness is not None
    report = {
        "schema": "direct-p04-w1408-32basis-separator-independent-v1",
        "passed": True,
        "Hom_basis_columns_replayed": len(results),
        "all_basis_duals_zero": True,
        "basis_results": results,
        "seed18_weight_plus_one_mutation_response": mutation_witness,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SEPARATOR, PREFLIGHT, SOURCE_SPAN,
                                      RAW648, Path(__file__))},
        "scope": "Independent full projected-source evaluation of one exact basis for each W1408 source Hom, paired with the audited constant or first-jet returns. All 32 basis columns are killed by the saved eight-row dual. This differs from the raw648 adjoint-unit evaluation but shares the gamma, projector and gauge-source inputs.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(results), mutation_witness)


if __name__ == "__main__":
    main()
