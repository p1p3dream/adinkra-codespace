#!/usr/bin/env python3
"""Native physical84 left16 by right84 N1 total768 selected Fhat rows."""
from __future__ import annotations

import hashlib
import itertools
import json
import math
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import p06_grade18_h3_type768_highest as action
import p06_grade24_h3_type768_physical_source as adapter
import p06_grade24_h3_f1_probe as pbw_api
import p06_selector_n1_128_live_total768_unit_rows as operator
import p06_selector_split_to_unit_fock_adapter as raw
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
LEFT = BASE / "actual-image-curvature-fourform-selector-n1-left16-probe.json"
PHASE = BASE / "actual-image-curvature-fourform-grade24-h3-type768-highest.json"
ADAPTER = BASE / "actual-image-selector-split-to-unit-physical-adapter-audit.json"
OUT = BASE / "actual-image-selector-n1-84-left16-right84-unit-rows.json"
INPUTS = (54817, 27031, 5737, 5992)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def wedge_records(vectors, triples):
    result = defaultdict(complex)
    for choices in itertools.product(*(adapter.vector_numerators(v) for v in vectors)):
        axes = [axis for axis, _ in choices]
        if len(set(axes)) != 3:
            continue
        coefficient = action.inversion_sign(axes)
        for _, value in choices:
            coefficient *= value
        result[44 + triples[tuple(sorted(axes))]] += coefficient
    return {key: value for key, value in result.items() if value}


def main():
    left = json.loads(LEFT.read_text())
    assert left["raw_abstract_and_split_arithmetic_passed"]
    assert json.loads(ADAPTER.read_text())["passed"]
    phases = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    triples = {triple: index for index, triple in
               enumerate(itertools.combinations(range(9), 3))}
    right = wedge_records((0, 1, 2), triples)
    assert right
    for root in range(4):
        raised = defaultdict(int)
        for slot, vector in enumerate((0, 1, 2)):
            moved = action.vector_raise(vector, root)
            if moved is None:
                continue
            changed = [0, 1, 2]
            changed[slot] = moved[0]
            if len(set(changed)) == 3:
                raised[tuple(sorted(changed))] += moved[1] * action.inversion_sign(changed)
        assert not any(raised.values())
    left_records = defaultdict(complex)
    for vectors, radical, coefficient in left["highest_seed"]:
        for physical, value in wedge_records(vectors, triples).items():
            left_records[(physical, radical)] += coefficient * phases[radical] * value
    left_records = {key: value for key, value in left_records.items() if value}
    assert len(left_records) == left["typed_source_record_count"] == 84
    records = defaultdict(complex)
    for (physical, radical), left_value in left_records.items():
        for right_physical, right_value in right.items():
            records[(physical, radical, right_physical)] += left_value * right_value
    typed = [[physical, radical, right_physical, *adapter.gaussian(value)]
             for (physical, radical, right_physical), value in sorted(records.items())
             if value]
    assert typed
    _, inverse_join = split.read_join()
    rotor = raw.load_h()
    pbw = pbw_api.load_pbw()
    inverse_pbw = {state: index for index, state in enumerate(pbw[0])}
    columns = []
    for literal_input in INPUTS:
        split_input = operator.inverse_phys(literal_input, rotor)
        ket = operator.contract(typed, split_input, inverse_join)
        support, scale, parts = operator.image(ket, rotor, pbw, inverse_pbw)
        columns.append({"unit_input": literal_input,
                        "inverse_input_support": len(split_input),
                        "split_ket_support": len(ket),
                        "unit_ket_support": support,
                        "integer_scale": scale,
                        "Fhat_support_real_imag": [len(part) for part in parts],
                        "selected_rows": {str(row): [part.get(row, 0) for part in parts]
                                          for row in (26898, 5739, 10647)}})
    control = operator.contract(typed, {(63, 7): Fraction(1)}, inverse_join)
    control_support, control_scale, control_parts = operator.image(
        control, rotor, pbw, inverse_pbw)
    assert len(control) == 27 and control_support == 228
    assert [len(part) for part in control_parts] == [4, 0]
    receipt = {
        "schema": "p06-selector-n1-84-left16-right84-unit-rows-v1",
        "passed": True,
        "left16_abstract_support": len(left["highest_seed"]),
        "left84_physical_records": len(left_records),
        "right84_highest_physical_support": len(right),
        "total_typed_records": len(typed),
        "columns": columns,
        "positive_control_split_input": [63, 7],
        "positive_control_split_support": len(control),
        "positive_control_unit_support": control_support,
        "positive_control_integer_scale": control_scale,
        "positive_control_Fhat_support_real_imag": [len(part) for part in control_parts],
        "scope": "Exact total-type768 highest product of reduced-left physical84 type16 and right physical84 highest, with native U_phys Morita/Fhat selected rows. Native split C_sigma of left16 is inherited only conditionally from the prior split arithmetic; this receipt does not independently certify it or the selector.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (LEFT, PHASE, ADAPTER, split.JOIN, pbw_api.PBW)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(typed), [column["Fhat_support_real_imag"] for column in columns])


if __name__ == "__main__":
    main()
