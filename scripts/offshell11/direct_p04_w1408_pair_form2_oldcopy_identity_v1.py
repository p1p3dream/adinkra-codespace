#!/usr/bin/env python3
"""Identify the W1408 form2 pair relation with old-vector-spinor paths."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import p04_aux_mixed_y_gauge_gate as gate
from direct_p04_w1408_a3_return_inventory_v1 import returns
from direct_p04_w1408_nonold_joint_source_screen_v2 import MATCH
from direct_p04_w1408_raw_source_hom_span_v1 import source
from direct_p04_w320_a3_return_degree1_explicit_basis_v1 import response
from direct_p04_w320_mixed_constant_source_basis_v1 import constant_source
from direct_p04_w320_w1408_corrected_selected_basis_v1 import basis_columns
from direct_splitting_p04_w320_projected_gauge_rank_search import projected

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SPAN = BASE / "w1408_raw_source_hom_span_v1.json"
GAUGE = BASE / "w1408_pair_relation_spatial_gauge_binder_v1.json"
FIXTURE = BASE / "p04_global_full_v1.fixture.json"
OUT = BASE / "w1408_pair_form2_oldcopy_identity_v1.json"
TRIPLE = (3, 4, 5)
OUTPUT_CHARGE = 0
COEFFICIENTS = (Fraction(144, 11), Fraction(-16, 11),
                Fraction(-144, 11), Fraction(-32, 11))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def determinant(matrix):
    work = [[Fraction(value) for value in row] for row in matrix]
    product = Fraction(1)
    for column in range(len(work)):
        pivot = next((row for row in range(column, len(work))
                      if work[row][column]), None)
        assert pivot is not None
        if pivot != column:
            work[pivot], work[column] = work[column], work[pivot]
            product *= -1
        value = work[column][column]
        product *= value
        for row in range(column + 1, len(work)):
            factor = work[row][column] / value
            work[row] = [a - factor * b for a, b in
                         zip(work[row], work[column])]
    return product


def main():
    assert not OUT.exists()
    span, gauge, fixture = [json.loads(path.read_text())
                            for path in (SPAN, GAUGE, FIXTURE)]
    assert all(item["passed"] for item in (span, gauge, fixture))
    assert gauge["unique_spatial_gauge_null_relation"] == ["form2", 1]
    assert fixture["selected_output"]["triple"] == list(TRIPLE)
    assert fixture["selected_output"]["return_charge"] == OUTPUT_CHARGE
    bf = fixture["selected_output"]["bf_cells"]
    assert bf == [[112, -1], [151, -1], [182, -1]]
    columns = basis_columns(span)
    constant = [order for name, copy, order, mode in columns
                if name == "form2" and copy == 1 and mode == 1]
    linear = [order for name, copy, order, mode in columns
              if name == "form2" and copy == 1 and mode == 0]
    assert len(constant) == 1
    matched = linear[MATCH["form2"]]
    independent_inputs = ((0, 14), (2, 16), (10, 17), (11, 16))
    minor_rows = []
    nonzero_new_rows = 0
    maximum_abs_residual = 0
    for index in range(55):
        for alpha in range(32):
            old = []
            for order in gate.FORM_ORDERS[:3]:
                y = [0] * 352
                gate.accumulate_y(y, "form2", index, order, alpha, 1)
                projected_y = projected(y)
                old.append(sum(value * projected_y[coordinate]
                               for coordinate, value in bf))
            w = constant_source("form2", index, alpha)
            old.append(response(w, TRIPLE, OUTPUT_CHARGE)[0])
            pair_source = source("form2", [(index, 1)], alpha, constant[0])
            linear_source = source("form2", [(index, 1)], alpha, matched)
            new = Fraction(180) * (returns(pair_source, OUTPUT_CHARGE)[1] -
                                   returns(linear_source, OUTPUT_CHARGE)[0])
            assert new.denominator == 1
            nonzero_new_rows += bool(new)
            predicted = sum(coefficient * value
                            for coefficient, value in zip(COEFFICIENTS, old))
            maximum_abs_residual = max(maximum_abs_residual,
                                       abs(predicted - new))
            if (index, alpha) in independent_inputs:
                minor_rows.append(old)
    assert maximum_abs_residual == 0
    assert nonzero_new_rows == 10
    assert len(minor_rows) == 4
    minor = determinant(minor_rows)
    assert minor != 0
    report = {
        "schema": "direct-p04-w1408-pair-form2-oldcopy-identity-v1",
        "passed": True,
        "physical_form2_copy1_generator_charge_rows_checked": 1760,
        "selected_spatial_old_A3_output": [list(TRIPLE), OUTPUT_CHARGE],
        "W1408_pair_relation_nonzero_rows": nonzero_new_rows,
        "old_vector_spinor_basis": [
            "BF_old o 11P320 o form2 momentum-linear raw order 0",
            "BF_old o 11P320 o form2 momentum-linear raw order 1",
            "BF_old o 11P320 o form2 momentum-linear raw order 2",
            "W320 interior derivative return o constant form2 source",
        ],
        "coefficients_for_180_times_W1408_pair_relation": [
            str(value) for value in COEFFICIENTS],
        "old_basis_four_by_four_exact_minor": str(minor),
        "minor_input_rows": [list(item) for item in independent_inputs],
        "maximum_absolute_exact_residual": str(maximum_abs_residual),
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SPAN, GAUGE, FIXTURE, Path(__file__))},
        "scope": "Exact identity on all physical form2-copy1 generator/charge inputs at one spatial old-A3 output and p=e0. Typed Spin(10) covariance plus the separately certified cyclicity of this output row extend it to all 3840 spatial outputs at this momentum. It shows the surviving gauge-null two-copy W1408 pair relation adds no spatial old-A3 response beyond the existing W320 first-jet mixed-return envelope. It does not identify the W1408 fields themselves with old gravitino, prove temporal-output equality, other arrows, or off-shell irreducibility.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), minor, nonzero_new_rows)


if __name__ == "__main__":
    main()
