#!/usr/bin/env python3
"""Compare gauge-null W1408 old-overlap sources to W320 first-jet paths."""

import hashlib
import json
import time
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import p04_aux_mixed_y_gauge_gate as gate
from direct_p04_w1408_a3_return_inventory_v1 import returns
from direct_p04_w1408_old_overlap_gauge_selected_v1 import MAPS
from direct_p04_w1408_raw_source_hom_span_v1 import hook_basis, source
from direct_p04_w1408_source_old_overlap_kernel_v1 import KERNEL
from direct_p04_w320_a3_return_degree1_explicit_basis_v1 import response
from direct_p04_w320_mixed_constant_source_basis_v1 import constant_source
from direct_p04_w320_w1408_corrected_selected_basis_v1 import basis_columns
from direct_p04_w1408_nonold_source_screen_v1 import insert_exact
from direct_p04_w1408_old_overlap_gauge_selected_v1 import nullspace
from direct_splitting_p04_w320_projected_gauge_rank_search import projected

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SPAN = BASE / "w1408_raw_source_hom_span_v1.json"
GAUGE = BASE / "w1408_old_overlap_gauge_complete_v1.json"
FIXTURE = BASE / "p04_global_full_v1.fixture.json"
OUT = BASE / "w1408_old_overlap_oldcopy_screen_v1.json"
NAMES = ("form1", "form2", "form3", "hook1", "hook2")
TRIPLE = (3, 4, 5)
RETURN_CHARGE = 0


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def physical_terms(name, index):
    if name == "hook2":
        return hook_basis(2, *gate.INDEX[name][index])
    if name == "hook1":
        a, b = gate.INDEX[name][index]
        if a == b:
            return [(index, 11)] + [
                (gate.INDEX[name].index((j, j)),
                 -gate.ETA[a] * gate.ETA[j]) for j in range(11)]
    return [(index, 1)]


def main():
    assert not OUT.exists()
    span, gauge, fixture = [json.loads(path.read_text())
                            for path in (SPAN, GAUGE, FIXTURE)]
    assert all(item["passed"] for item in (span, gauge, fixture))
    assert gauge["full_gauge_kernel_dimension"] == 3
    assert fixture["selected_output"]["triple"] == list(TRIPLE)
    assert fixture["selected_output"]["return_charge"] == RETURN_CHARGE
    bf = fixture["selected_output"]["bf_cells"]
    columns = basis_columns(span)
    result = {}
    started = time.monotonic()
    for name in NAMES:
        w_orders = [order for n, copy, order, mode in columns
                    if n == name and copy == 0 and mode == 0]
        assert len(w_orders) == len(KERNEL[name])
        old_orders = (gate.FORM_ORDERS if name.startswith("form") else
                      gate.H1_ORDERS if name == "hook1" else gate.HOOK_ORDERS)

        @lru_cache(maxsize=None)
        def raw_row(index, alpha):
            old = []
            for order in old_orders:
                y = [0] * 352
                gate.accumulate_y(y, name, index, order, alpha, 1)
                projected_y = projected(y)
                old.append(sum(value * projected_y[coordinate]
                               for coordinate, value in bf))
            constant = constant_source(name, index, alpha)
            old.extend(response(constant, TRIPLE, RETURN_CHARGE))
            new = 0
            for coefficient, order in zip(KERNEL[name], w_orders):
                if coefficient:
                    image = source(name, [(index, 1)], alpha, order)
                    value = Fraction(180) * returns(image, RETURN_CHARGE)[0]
                    assert value.denominator == 1
                    new += coefficient * int(value)
            return tuple(old) + (new,)

        rows = []
        old_basis = {}
        joined_basis = {}
        witnesses = []
        for index in range(len(gate.INDEX[name])):
            terms = physical_terms(name, index)
            for alpha in range(32):
                row = [sum(weight * raw_row(j, alpha)[column]
                           for j, weight in terms)
                       for column in range(len(old_orders) + 3)]
                rows.append(row)
                insert_exact(old_basis, row[:-1])
                pivot = insert_exact(joined_basis, row)
                if pivot is not None:
                    witnesses.append({"physical_generator_index": index,
                                      "source_charge": alpha,
                                      "pivot": pivot,
                                      "row": row})
            if index and index % 100 == 0:
                print(name, "index", index, "old_rank", len(old_basis),
                      "joined_rank", len(joined_basis),
                      "elapsed_s", round(time.monotonic() - started, 1),
                      flush=True)
        coefficients = None
        if len(old_basis) == len(joined_basis):
            _, kernel = nullspace([item["row"] for item in witnesses],
                                  len(old_orders) + 3)
            relation = next((vector for vector in kernel if vector[-1]), None)
            assert relation is not None
            coefficients = [-value / relation[-1] for value in relation[:-1]]
            assert all(sum(coefficient * value
                           for coefficient, value in zip(coefficients, row[:-1]))
                       == row[-1] for row in rows)
        result[name] = {
            "physical_generator_charge_rows": len(rows),
            "W320_firstjet_outer_columns": len(old_orders) + 2,
            "W320_selected_output_exact_rank": len(old_basis),
            "joined_W320_W1408_exact_rank": len(joined_basis),
            "W1408_adds_selected_output_rank": len(joined_basis) > len(old_basis),
            "W1408_180_scaled_response_as_W320_coefficients": (
                [str(value) for value in coefficients]
                if coefficients is not None else None),
            "selected_exact_witness_rows": witnesses,
            "raw_generator_charge_cache_size": raw_row.cache_info().currsize,
        }
        print(name, len(rows), len(old_basis), len(joined_basis),
              "elapsed_s", round(time.monotonic() - started, 1), flush=True)
    report = {
        "schema": "direct-p04-w1408-old-overlap-oldcopy-screen-v1",
        "passed": True,
        "selected_gauge_null_source_types": [list(item) for item in MAPS],
        "per_source_type": result,
        "selected_spatial_old_A3_output": [list(TRIPLE), RETURN_CHARGE],
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SPAN, GAUGE, FIXTURE, Path(__file__))},
        "scope": "Exact comparison of each W1408 old-overlap degree-one source map with the complete W320 first-jet outer envelope on projected physical source inputs, one copy per type, at p=e0 and one spatial old-A3 output. The three strict gauge-null combinations use these types across auxiliary copies. A rank increment demonstrates a response outside W320; no increment comes with a verified exact coefficient identity. Spin(10) covariance and cyclicity can extend selected-output identities to all spatial outputs. S32 source/return channels and other transformation arrows are not included.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), round(time.monotonic() - started, 1))


if __name__ == "__main__":
    main()
