#!/usr/bin/env python3
"""Native Morita and U_phys Fhat rows for the two live N1 128 sectors."""
from __future__ import annotations

import hashlib
import json
import math
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import p06_grade24_h3_f1_probe as pbw_api
import p06_grade24_h3_right_q_type768_probe as fhat_api
import p06_selector_split_to_unit_fock_adapter as raw
import p06_selector_split_to_unit_physical_adapter_audit as physical
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
SOURCE = BASE / "actual-image-selector-n1-128-live-total768-physical-source.json"
ADAPTER = BASE / "actual-image-selector-split-to-unit-physical-adapter-audit.json"
OUT = BASE / "actual-image-selector-n1-128-live-total768-unit-rows.json"
INPUTS = (54817, 27031, 5737, 5992)
TARGET_ROWS = (26898, 5739, 10647)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def multiply(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def inverse_phys(unit_state, rotor):
    inverse = raw.inverse_unit_state(unit_state, rotor)
    return {(a, r): (-value if (a.bit_count() * r.bit_count()) & 1 else value)
            for (a, r), value in inverse.items()}


def contract(records, split_input, inverse_join, morita_parity=1):
    by_right = defaultdict(list)
    for left, radical, right, real, imaginary in records:
        by_right[right].append((left, radical, (real, imaginary)))
    output = defaultdict(lambda: (Fraction(0), Fraction(0)))
    for (right_active, dual), scalar in split_input.items():
        right_label = right_active ^ 255
        charge_sign = -1 if (right_active & 0xaa).bit_count() & 1 else 1
        for right, source_terms in by_right.items():
            coefficient = inverse_join[right].get(right_label)
            if coefficient is None:
                continue
            right_value = tuple(charge_sign * part for part in coefficient)
            for left, radical, value in source_terms:
                step, target_radical = split.prime_act(radical, dual)
                if not step:
                    continue
                product = multiply(value, right_value)
                for target_active, left_value in inverse_join[left].items():
                    target = (target_active << 8) | target_radical
                    term = multiply(product, left_value)
                    previous = output[target]
                    output[target] = (previous[0] + morita_parity * scalar * step * term[0],
                                      previous[1] + morita_parity * scalar * step * term[1])
    return {key: value for key, value in output.items() if value != (0, 0)}


def image(source, rotor, pbw, inverse_pbw):
    unit = defaultdict(lambda: (Fraction(0), Fraction(0)))
    for split_state, value in source.items():
        for target, coefficient in physical.physical_basis(
                split_state >> 8, split_state & 255, rotor).items():
            previous = unit[target]
            unit[target] = (previous[0] + coefficient * value[0],
                            previous[1] + coefficient * value[1])
    unit = {key: value for key, value in unit.items() if value != (0, 0)}
    scale = math.lcm(*(part.denominator for value in unit.values() for part in value)) if unit else 1
    parts = []
    for component in (0, 1):
        vector = {key: int(value[component] * scale)
                  for key, value in unit.items() if value[component]}
        parts.append(fhat_api.left_f_after_t(vector, pbw, inverse_pbw)[0]
                     if vector else {})
    return len(unit), scale, parts


def main():
    typed = json.loads(SOURCE.read_text())
    assert typed["passed"] and len(typed["entries"]) == 2
    assert json.loads(ADAPTER.read_text())["passed"]
    rotor = raw.load_h()
    _, inverse_join = split.read_join()
    pbw = pbw_api.load_pbw()
    inverse_pbw = {state: index for index, state in enumerate(pbw[0])}
    entries = []
    controls = {231: (191, 1), 36: (55, 174)}
    expected_first = {231: [[5673, -10813440], [5729, -21626880]],
                      36: [[5865, -5406720], [10390, -108134400]]}
    for item in typed["entries"]:
        columns = []
        for literal_input in INPUTS:
            split_input = inverse_phys(literal_input, rotor)
            split_output = contract(item["free_records"], split_input, inverse_join,
                                    morita_parity=-1)
            unit_support, scale, images = image(split_output, rotor, pbw, inverse_pbw)
            columns.append({"unit_input": literal_input,
                            "inverse_input_support": len(split_input),
                            "contracted_split_support": len(split_output),
                            "unit_ket_support": unit_support,
                            "integer_scale": scale,
                            "Fhat_support_real_imag": [len(part) for part in images],
                            "selected_output_rows": {str(row): [part.get(row, 0) for part in images]
                                                     for row in TARGET_ROWS},
                            "first_Fhat_real": [min(images[0]), images[0][min(images[0])]]
                            if images[0] else None})
        active, radial = controls[item["left_dimension"]]
        control_source = contract(item["free_records"],
                                  {(active, radial): Fraction(1)}, inverse_join,
                                  morita_parity=-1)
        control_unit_support, control_scale, control_image = image(
            control_source, rotor, pbw, inverse_pbw)
        assert control_source and (control_image[0] or control_image[1])
        first_cells = [[min(part), part[min(part)]] if part else None
                       for part in control_image]
        assert first_cells == expected_first[item["left_dimension"]]
        entries.append({"left_dimension": item["left_dimension"], "columns": columns,
                        "positive_control_split_input": [active, radial],
                        "positive_control_source_support": len(control_source),
                        "positive_control_unit_support": control_unit_support,
                        "positive_control_integer_scale": control_scale,
                        "positive_control_Fhat_support_real_imag":
                        [len(part) for part in control_image],
                        "positive_control_first_Fhat_real_imag": first_cells})
    receipt = {
        "schema": "p06-selector-n1-128-live-total768-unit-rows-v1",
        "passed": True,
        "morita_parity": "-1 for odd physical128 left and odd physical128 right; this global sign does not change zero columns",
        "entries": entries,
        "scope": "Exact selected U_phys unit-Fock Fhat operator columns for the two source-surviving physical128 N1 total768 highest lines. Right spectator uses C_F J^-1 with complement and phase. This is a bounded selected-row test, not a full correction-image quotient or selector verdict.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (SOURCE, ADAPTER, split.JOIN, pbw_api.PBW,
                          Path(raw.__file__), Path(physical.__file__))},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), [(item["left_dimension"], [column["Fhat_support_real_imag"]
                         for column in item["columns"]]) for item in entries])


if __name__ == "__main__":
    main()
