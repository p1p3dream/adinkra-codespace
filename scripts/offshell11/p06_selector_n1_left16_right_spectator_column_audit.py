#!/usr/bin/env python3
"""Selected full-operator columns with the right-active physical84 spectator."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from math import lcm
from pathlib import Path

import p06_grade24_h3_f1_probe as pbw_api
import p06_grade24_h3_right_q_type768_probe as fhat_api
import p06_grade24_h3_type768_physical_source as physical_api
import p06_selector_n1_left16_independent_audit as n1
import p06_selector_split_to_unit_fock_adapter as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
SOURCE = P06 / "actual-image-curvature-fourform-selector-n1-left16-probe.json"
PHASE = P06 / "actual-image-curvature-fourform-grade24-h3-type768-highest.json"
ADAPTER = P06 / "actual-image-selector-split-to-unit-fock-adapter.json"
OUT = P06 / "actual-image-curvature-fourform-selector-n1-left16-right-spectator-column-audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def physical_right_covector(inverse_join, triples):
    physical = defaultdict(int)
    for choices in itertools.product(*(physical_api.vector_numerators(i) for i in (1, 2, 3))):
        axes = [entry[0] for entry in choices]
        parity = sum(axes[i] > axes[j] for i in range(3) for j in range(i + 1, 3))
        value = -1 if parity & 1 else 1
        for _, factor in choices:
            value *= factor
        physical[44 + triples[tuple(sorted(axes))]] += value
    active = defaultdict(complex)
    for row, coefficient in physical.items():
        for state, (real, imag) in inverse_join[row].items():
            active[state] += coefficient * complex(real, imag)
    assert {key: value for key, value in active.items() if value} == {232: 32}
    y = {state: (-1 if (state & 0xaa).bit_count() & 1 else 1)
         * active.get(state ^ 255, 0) for state in range(256)}
    assert {key: value for key, value in y.items() if value} == {23: -32}
    return {23: -32}


def main():
    assert json.loads(ADAPTER.read_text())["passed"]
    source = json.loads(SOURCE.read_text())
    phases = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    seed = [(tuple(vectors), spinor, factor)
            for vectors, spinor, factor in source["highest_seed"]]
    triples = {triple: i for i, triple in enumerate(itertools.combinations(range(9), 3))}
    records = n1.source_records(seed, phases, triples)
    _, inverse_join = cd.read_join()
    y = physical_right_covector(inverse_join, triples)
    h = adapter.load_h()
    pbw = pbw_api.load_pbw()
    inverse_pbw = {state: i for i, state in enumerate(pbw[0])}
    columns = []
    arbitrary_bra_row = None
    for input_state, selected_output in ((54817, 26898), (5992, 27543), (27031, 5739)):
        inverse = adapter.inverse_unit_state(input_state, h)
        reconstruction = defaultdict(Fraction)
        for (active, radial), coefficient in inverse.items():
            for state, value in adapter.basis(active, radial, h).items():
                reconstruction[state] += coefficient * value
        assert {key: value for key, value in reconstruction.items() if value} == {
            input_state: Fraction(1)}
        if input_state == 54817:
            reachable = sorted({radial for active, radial in inverse})
            assert len(reachable) == 32 and 19 not in reachable
            row_values = {}
            for radial in reachable + [19]:
                split_column = n1.fock_source(records, radial, inverse_join)
                unit_column = defaultdict(int)
                for source_state, (real, imag) in split_column.items():
                    assert imag == 0
                    for target, factor in adapter.basis(source_state >> 8,
                                                        source_state & 255, h).items():
                        unit_column[target] += factor * real
                unit_column = {key: value for key, value in unit_column.items() if value}
                image = fhat_api.left_f_after_t(unit_column, pbw, inverse_pbw)[0]
                row_values[radial] = image.get(selected_output, 0)
            assert all(row_values[radial] == 0 for radial in reachable)
            assert row_values[19] == 6082560
            arbitrary_bra_row = {
                "unit_input": input_state,
                "output": selected_output,
                "split_inverse_radials": reachable,
                "all_reachable_left16_Fhat_rows_zero": True,
                "unreachable_positive_control": [19, row_values[19]],
            }
        contracted = [(radial, coefficient * y[active])
                      for (active, radial), coefficient in inverse.items() if active in y]
        ket = defaultdict(lambda: [Fraction(0), Fraction(0)])
        for radial, coefficient in contracted:
            split = n1.fock_source(records, radial, inverse_join)
            for source_state, (real, imag) in split.items():
                for target, factor in adapter.basis(source_state >> 8,
                                                    source_state & 255, h).items():
                    ket[target][0] += coefficient * factor * real
                    ket[target][1] += coefficient * factor * imag
        ket = {key: tuple(value) for key, value in ket.items()
               if any(value)}
        denominator = lcm(*(value.denominator for pair in ket.values() for value in pair)) if ket else 1
        images = []
        for part in (0, 1):
            integer = {state: int(value[part] * denominator)
                       for state, value in ket.items() if value[part]}
            images.append(fhat_api.left_f_after_t(integer, pbw, inverse_pbw)[0] if integer else {})
        columns.append({
            "input": input_state,
            "inverse_support": len(inverse),
            "contracted_right_spectator_labels": [[radial, str(value)]
                                                   for radial, value in contracted],
            "unit_ket_support": len(ket),
            "integer_scale": denominator,
            "Fhat_real_support": len(images[0]),
            "Fhat_imag_support": len(images[1]),
            "selected_output": selected_output,
            "selected_Fhat_real_scaled": images[0].get(selected_output, 0),
            "selected_Fhat_imag_scaled": images[1].get(selected_output, 0),
        })
    assert columns[0]["contracted_right_spectator_labels"] == []
    assert columns[1]["contracted_right_spectator_labels"] == [[104, "-1/64"]]
    inverse_control = adapter.inverse_unit_state(27031, h)
    assert inverse_control[(237, 19)] == Fraction(-1, 4096)
    control_value = inverse_control[(237, 19)] * 6082560
    assert control_value == -1485
    report = {
        "schema": "p06-selector-n1-left16-right-spectator-column-audit-v1",
        "passed": True,
        "right_physical84_active_covector": [[23, -32]],
        "arbitrary_right_bra_selected_row": arbitrary_bra_row,
        "independent_nonzero_bra_control": {
            "unit_input": 27031, "right_active_bra_basis": 237,
            "split_radial": 19, "inverse_coefficient": "-1/4096",
            "unit_Fhat_row_from_radial19": 6082560,
            "full_operator_row": str(control_value),
        },
        "columns": columns,
        "operator_contract": "X_unit=U_cd X_split U_cd^-1; X_split=a y^T tensor radial source. The right spectator y is contracted with the exact sparse split preimage of each literal unit input before ket transport.",
        "scope": "Three exact full-operator columns for one reduced-left16 tensor right84 highest source. At input54817/output26898 this left16 highest contributes zero for every right-active bra, since all reachable split radial columns have zero unit Fhat row. Other reduced-left types and the complete selector correction module remain open.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SOURCE, PHASE, ADAPTER, cd.JOIN, pbw_api.PBW)},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT), [(x["input"], x["contracted_right_spectator_labels"],
                          x["selected_Fhat_real_scaled"]) for x in columns])


if __name__ == "__main__":
    main()
