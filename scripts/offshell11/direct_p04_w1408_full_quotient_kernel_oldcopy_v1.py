#!/usr/bin/env python3
"""Compare W1408 first-jet quotient-kernel families with W320 paths."""

import hashlib
import json
import time
from functools import lru_cache
from fractions import Fraction
from pathlib import Path

from certify_charge_channel_basis import product
import p04_aux_mixed_y_gauge_gate as gate
from direct_p04_w1408_a3_return_inventory_v1 import returns
from direct_p04_w1408_nonold_joint_source_screen_v2 import MATCH
from direct_p04_w1408_nonold_source_screen_v1 import insert_exact
from direct_p04_w1408_old_overlap_gauge_selected_v1 import nullspace
from direct_p04_w1408_raw_source_hom_span_v1 import hook_basis
from direct_p04_w1408_source_old_overlap_kernel_v1 import KERNEL
from direct_p04_w320_a3_return_degree1_explicit_basis_v1 import response
from direct_p04_w320_mixed_constant_source_basis_v1 import constant_source
from direct_p04_w320_w1408_corrected_selected_basis_v1 import basis_columns
from direct_splitting_p04_w320_projected_gauge_rank_search import projected
from p04_new_fermion1408_hook429_probe_v2 import projector

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SPAN = BASE / "w1408_raw_source_hom_span_v1.json"
FIRST = BASE / "w1408_full_firstjet_nonold_quotient_v1.json"
FIXTURE = BASE / "p04_global_full_v1.fixture.json"
PREVIOUS = BASE / "w1408_old_overlap_oldcopy_screen_v1.json"
OUT = BASE / "w1408_full_quotient_kernel_oldcopy_v1.json"
NAMES = ("form2", "form3", "hook2", "hook3")
TRIPLE = (3, 4, 5)
RETURN_CHARGE = 0
PAIRS = [(a, b) for a in range(11) for b in range(a + 1, 11)]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    span, first, fixture, previous = [json.loads(path.read_text())
                                      for path in (SPAN, FIRST, FIXTURE, PREVIOUS)]
    assert all(item["passed"] for item in (span, first, fixture, previous))
    assert first["full_nonold_quotient_exact_kernel_dimension"] == 21
    bf = fixture["selected_output"]["bf_cells"]
    assert bf == [[112, -1], [151, -1], [182, -1]]
    adjoints = {}
    for mode in (0, 1, 2):
        values = {}
        for a, b in PAIRS:
            for spin in range(32):
                value = Fraction(180) * returns(
                    projector({(a, b, spin): 1}), RETURN_CHARGE)[mode]
                assert value.denominator == 1
                values[a, b, spin] = int(value)
        adjoints[mode] = values

    @lru_cache(maxsize=50000)
    def raw_response_all(name, index, order, mode):
        indices = gate.INDEX[name][index]
        swapped = tuple("y" if label == "x" else
                        "x" if label == "y" else label for label in order)
        out = [0] * 32
        for a, b in PAIRS:
            factors = {"x": gate.G[a], "y": gate.G[b], "p": gate.G[0]}
            metric = gate.ETA[a] * gate.ETA[b]
            if name.startswith("form"):
                factors["A"] = gate.word(gate.G, indices)
                for axis in indices:
                    metric *= gate.ETA[axis]
            else:
                i, exterior = indices
                factors["i"] = gate.G[i]
                factors["A"] = gate.word(gate.G, exterior)
                metric *= gate.ETA[i]
                for axis in exterior:
                    metric *= gate.ETA[axis]
            for sequence, orientation in ((order, 1), (swapped, -1)):
                gamma = gate.IDENTITY
                for label in sequence:
                    gamma = product(gamma, factors[label])
                for charge, (spin, sign) in enumerate(gamma):
                    out[charge] += (orientation * metric * sign *
                                    adjoints[mode][a, b, spin])
        return tuple(out)

    columns = basis_columns(span)
    results = {}
    started = time.monotonic()
    for name in NAMES:
        linear = [order for n, copy, order, mode in columns
                  if n == name and copy == 0 and mode == 0]
        constant = [order for n, copy, order, mode in columns
                    if n == name and copy == 0 and mode == 1]
        assert len(linear) == len(KERNEL[name]) and len(constant) == 1
        old_orders = (gate.FORM_ORDERS if name.startswith("form") else
                      gate.HOOK_ORDERS)

        @lru_cache(maxsize=None)
        def old_raw(index, charge):
            values = []
            for order in old_orders:
                y = [0] * 352
                gate.accumulate_y(y, name, index, order, charge, 1)
                z = projected(y)
                values.append(sum(weight * z[coordinate]
                                  for coordinate, weight in bf))
            values.extend(response(constant_source(name, index, charge),
                                   TRIPLE, RETURN_CHARGE))
            return tuple(values)

        @lru_cache(maxsize=None)
        def new_raw(index):
            images = [raw_response_all(name, index, order, 0)
                      for order in linear]
            const1 = raw_response_all(name, index, constant[0], 1)
            const2 = raw_response_all(name, index, constant[0], 2)
            return tuple(tuple(
                sum(coefficient * image[charge]
                    for coefficient, image in zip(KERNEL[name], images))
                if family == 0 else
                const1[charge] - images[MATCH[name]][charge]
                if family == 1 else const2[charge]
                for family in range(3)) for charge in range(32))

        old_basis = {}
        joined_basis = {}
        selected = []
        rows = []
        for index in range(len(gate.INDEX[name])):
            terms = (hook_basis(int(name[-1]), *gate.INDEX[name][index])
                     if name.startswith("hook") else [(index, 1)])
            for charge in range(32):
                old = [sum(weight * old_raw(j, charge)[column]
                           for j, weight in terms)
                       for column in range(len(old_orders) + 2)]
                new = [sum(weight * new_raw(j)[charge][family]
                           for j, weight in terms)
                       for family in range(3)]
                row = old + new
                rows.append(row)
                insert_exact(old_basis, old)
                pivot = insert_exact(joined_basis, row)
                if pivot is not None:
                    selected.append({"physical_generator_index": index,
                                     "source_charge": charge,
                                     "pivot": pivot,
                                     "row": row})
            if index and index % 200 == 0:
                print(name, "index", index, "ranks", len(old_basis),
                      len(joined_basis), "elapsed_s",
                      round(time.monotonic() - started, 1), flush=True)
        coefficients = []
        if len(old_basis) == len(joined_basis):
            for family in range(3):
                _, kernel = nullspace(
                    [item["row"][:len(old_orders) + 2] +
                     [item["row"][len(old_orders) + 2 + family]]
                     for item in selected], len(old_orders) + 3)
                relation = next((vector for vector in kernel if vector[-1]), None)
                assert relation is not None
                vector = [-value / relation[-1] for value in relation[:-1]]
                assert all(sum(coefficient * value for coefficient, value in
                               zip(vector, row[:len(old_orders) + 2])) ==
                           row[len(old_orders) + 2 + family] for row in rows)
                coefficients.append([str(value) for value in vector])
        results[name] = {
            "physical_generator_charge_rows": len(rows),
            "W320_firstjet_columns": len(old_orders) + 2,
            "W1408_kernel_family_columns": [
                "old_overlap_degree_one_source_constant_return",
                "constant_source_pair_return_minus_matched_degree_one_source_constant_return",
                "constant_source_momentum_contraction_return",
            ],
            "W320_selected_output_exact_rank": len(old_basis),
            "joined_W320_W1408_exact_rank": len(joined_basis),
            "coefficients_for_180_times_W1408_families": coefficients,
            "selected_exact_witness_rows": selected,
        }
        print(name, len(rows), len(old_basis), len(joined_basis),
              round(time.monotonic() - started, 1), flush=True)
        old_raw.cache_clear()
        new_raw.cache_clear()
    report = {
        "schema": "direct-p04-w1408-full-quotient-kernel-oldcopy-v1",
        "passed": True,
        "per_source_type": results,
        "W1408_columns_tested_per_source_type": 3,
        "selected_spatial_old_A3_output": [list(TRIPLE), RETURN_CHARGE],
        "elapsed_seconds": round(time.monotonic() - started, 2),
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SPAN, FIRST, FIXTURE, PREVIOUS,
                                      Path(__file__))},
        "scope": "Complete projected physical input comparison of the three W1408 first-jet non-old quotient-kernel families for each source type admitting a constant source, one copy per type, against the full W320 first-jet mixed-return envelope at p=e0 and one spatial old-A3 output. Form copies have identical source formulas. Exact equality at this output can be propagated to all spatial outputs using typed Spin10 covariance and cyclicity. S32, temporal outputs, other arrows, gauge cancellations and irreducibility remain outside scope.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), report["elapsed_seconds"])


if __name__ == "__main__":
    main()
