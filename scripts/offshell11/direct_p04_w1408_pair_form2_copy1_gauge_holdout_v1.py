#!/usr/bin/env python3
"""Hold out spatial outputs for the gauge-null form2-copy1 pair relation."""

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import p04_aux_mixed_y_gauge_gate as gate
from direct_p04_w1408_a3_return_covariance_v1 import return_map
from direct_p04_w1408_a3_return_inventory_v1 import action
from direct_p04_w1408_nonold_joint_source_screen_v2 import MATCH
from direct_p04_w1408_raw_source_hom_span_v1 import source
from direct_p04_w320_w1408_corrected_selected_basis_v1 import basis_columns

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SPAN = BASE / "w1408_raw_source_hom_span_v1.json"
RANK = BASE / "w1408_pair_relation_gauge_rank_v1.json"
OUT = BASE / "w1408_pair_form2_copy1_gauge_holdout_v1.json"
TRIPLES = [(1, 2, 3), (2, 4, 6), (3, 4, 5),
           (4, 7, 10), (5, 8, 9), (7, 8, 10)]
CHARGES = (0, 3, 17, 31)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def constant_return(w, triple, charge):
    total = 0
    for (a, b, spin), value in w.items():
        if a in triple or b in triple:
            continue
        target, sign = action((a, b) + triple)[spin]
        if target == charge:
            total += value * sign
    return total


def main():
    assert not OUT.exists()
    span, rank = [json.loads(path.read_text()) for path in (SPAN, RANK)]
    assert span["passed"] and rank["passed"]
    assert rank["exact_selected_gauge_rank"] == 5
    columns = basis_columns(span)
    constant = [order for name, copy, order, mode in columns
                if name == "form2" and copy == 1 and mode == 1]
    linear = [order for name, copy, order, mode in columns
              if name == "form2" and copy == 1 and mode == 0]
    assert len(constant) == 1
    gauge_inputs = []
    for epsilon in range(32):
        for beta in range(32):
            terms = [(index, value) for copy, index, value in
                     gate.sources("form2", epsilon, beta) if copy == 1]
            if terms:
                for alpha in ((7 * epsilon + 3 * beta) % 32,
                              (7 * epsilon + 3 * beta + 11) % 32):
                    gauge_inputs.append((alpha, beta, epsilon, terms))
                if len(gauge_inputs) >= 32:
                    break
        if len(gauge_inputs) >= 32:
            break
    assert len(gauge_inputs) == 32
    checked = 0
    first_failure = None
    nonzero_source_images = 0
    for alpha, beta, epsilon, terms in gauge_inputs:
        pair_source = defaultdict(int)
        linear_source = defaultdict(int)
        for index, weight in terms:
            for key, value in source("form2", [(index, weight)],
                                     alpha, constant[0]).items():
                pair_source[key] += value
            for key, value in source("form2", [(index, weight)],
                                     alpha, linear[MATCH["form2"]]).items():
                linear_source[key] += value
        nonzero_source_images += any(pair_source.values()) or any(
            linear_source.values())
        for triple in TRIPLES:
            for charge in CHARGES:
                paired = return_map(pair_source, charge, 0,
                                    "pair_gamma").get(triple, 0)
                direct = constant_return(linear_source, triple, charge)
                checked += 1
                if paired != direct and first_failure is None:
                    first_failure = [alpha, beta, epsilon,
                                     list(triple), charge,
                                     str(paired), str(direct)]
    assert first_failure is None
    report = {
        "schema": "direct-p04-w1408-pair-form2-copy1-gauge-holdout-v1",
        "passed": True,
        "gauge_inputs_checked": len(gauge_inputs),
        "nonzero_source_image_inputs": nonzero_source_images,
        "spatial_targets": [list(item) for item in TRIPLES],
        "return_charges": list(CHARGES),
        "exact_output_cells_checked": checked,
        "first_failure": first_failure,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SPAN, RANK, Path(__file__))},
        "scope": "Independent direct source and arbitrary-spatial-target return formulas for the form2-copy1 pair-gamma-minus-matched-degree-one relation on 32 gauge inputs, six spatial A3 targets and four return charges. The full 32^3 gauge scan is at one output. Covariance and output cyclicity, not this holdout alone, are needed to infer all-output gauge descent.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), checked, nonzero_source_images)


if __name__ == "__main__":
    main()
