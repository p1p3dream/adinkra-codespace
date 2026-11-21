#!/usr/bin/env python3
"""Exact live N1 left576 total768 line in the native B8 physical tensor frame."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from math import lcm
from pathlib import Path

import p06_grade18_h3_type768_highest as action
import p06_grade24_h3_f1_probe as unit_api
import p06_grade24_h3_right_q_type768_probe as fhat_api
import p06_grade24_h3_type768_highest_gate as gamma_api
import p06_grade24_h3_type768_physical_source as physical
import p06_selector_n1_44_left576_128_source_screen as left44
import p06_selector_split_to_unit_fock_adapter as bridge
import vector_grade14_strict_source_m_row_exact as mrow
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
HIGHEST = P06 / "actual-image-selector-n1-44-right84-total768-highest.json"
LEFT = P06 / "actual-image-selector-n1-44-left576-128-source-screen.json"
ADAPTER = P06 / "actual-image-selector-split-to-unit-fock-adapter.json"
PHYSICAL_ADAPTER = P06 / "actual-image-selector-split-to-unit-physical-adapter-independent-audit.json"
OUT = P06 / "actual-image-selector-n1-44-total768-physical-frame.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def mul(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def gaussian(z):
    assert z.real == int(z.real) and z.imag == int(z.imag)
    return int(z.real), int(z.imag)


def basis_phys(active, radial, h):
    phase = -1 if (active.bit_count() * radial.bit_count()) & 1 else 1
    return {state: phase * value
            for state, value in bridge.basis(active, radial, h).items()}


def inverse_phys(unit_state, h):
    inverse = bridge.inverse_unit_state(unit_state, h)
    return {(active, radial): (-value if (active.bit_count() * radial.bit_count()) & 1
                               else value)
            for (active, radial), value in inverse.items()}


def gamma_trace(seed, gamma, phases):
    out = defaultdict(int)
    for entry in seed:
        u, v = entry["metric_pair"]
        spinor = entry["radical_spinor"]
        right = tuple(entry["right_threeform"])
        coefficient = entry["coefficient"]
        for contracted, remaining in ((u, v), (v, u)):
            matrix = gamma[gamma_api.PHYSICAL_GAMMA_INDEX[contracted]]
            for row in range(16):
                value = matrix[row][spinor]
                if value:
                    out[(remaining, row, right)] += (
                        coefficient * phases[spinor] * value * phases[row])
    return {key: value for key, value in out.items() if value}


def physical_records(seed, phases):
    triples = {triple: i for i, triple in enumerate(itertools.combinations(range(9), 3))}
    out = defaultdict(complex)
    for entry in seed:
        u, v = entry["metric_pair"]
        spinor = entry["radical_spinor"]
        right = entry["right_threeform"]
        coefficient = entry["coefficient"] * phases[spinor]
        for j, left_factor in physical.vector_numerators(u):
            for k, right_factor in physical.vector_numerators(v):
                for factors in itertools.product(*(physical.vector_numerators(x) for x in right)):
                    axes = [x[0] for x in factors]
                    if len(set(axes)) < 3:
                        continue
                    value = coefficient * left_factor * right_factor * action.inversion_sign(axes)
                    for _, factor in factors:
                        value *= factor
                    right_index = 44 + triples[tuple(sorted(axes))]
                    if j <= k:
                        out[(j, k, spinor, right_index)] += value
                    if k <= j:
                        out[(k, j, spinor, right_index)] += value
    return {key: gaussian(value) for key, value in out.items() if value}


def fixed_right_source(records, right, dual, pindex, inverse):
    left_records = {(pindex[(j, k)], spinor): value
                    for (j, k, spinor, r), value in records.items()
                    if r == right and (j, k) in pindex}
    return left44.fock_source(left_records, dual, inverse)


def contract_operator(records, right_input, pindex, inverse):
    """X_split=(left physical ket)(C_F J^-1 right physical bra)⊗prime_r."""
    result = defaultdict(lambda: (Fraction(0), Fraction(0)))
    for (right_active, dual), scalar in right_input.items():
        for (j, k, spinor, right), value in records.items():
            right_coefficient = inverse[right].get(right_active ^ 255)
            if right_coefficient is None:
                continue
            sign = -1 if (right_active & 0xaa).bit_count() & 1 else 1
            step, radial = split.prime_act(spinor, dual)
            if not step:
                continue
            left_index = pindex.get((j, k))
            if left_index is None:
                continue
            product = mul(value, (sign * right_coefficient[0],
                                  sign * right_coefficient[1]))
            for left_active, left_coefficient in inverse[left_index].items():
                target = (left_active << 8) | radial
                old = result[target]
                new = mul(product, left_coefficient)
                result[target] = (old[0] + scalar * step * new[0],
                                  old[1] + scalar * step * new[1])
    return {key: value for key, value in result.items() if value != (0, 0)}


def image(split_ket, h, pbw, inverse_pbw):
    unit = defaultdict(lambda: (Fraction(0), Fraction(0)))
    for source, value in split_ket.items():
        for target, coefficient in basis_phys(source >> 8, source & 255, h).items():
            old = unit[target]
            unit[target] = (old[0] + coefficient * value[0],
                            old[1] + coefficient * value[1])
    unit = {key: value for key, value in unit.items() if value != (0, 0)}
    denominator = lcm(*(value.denominator for pair in unit.values() for value in pair)) if unit else 1
    parts = []
    for component in (0, 1):
        vector = {key: int(value[component] * denominator)
                  for key, value in unit.items() if value[component]}
        parts.append(fhat_api.left_f_after_t(vector, pbw, inverse_pbw)[0] if vector else {})
    return len(unit), denominator, parts


def main() -> None:
    highest = json.loads(HIGHEST.read_text())
    left = json.loads(LEFT.read_text())
    assert highest["passed"] and left["passed"]
    assert left["left576_all256_native_split_C_sigma_columns_zero"]
    assert json.loads(ADAPTER.read_text())["passed"]
    assert json.loads(PHYSICAL_ADAPTER.read_text())["passed"]
    phases = json.loads(left44.PHASE.read_text())["abstract_spinor_phase_from_physical"]
    gamma = gamma_api.read_gamma()
    first, second = highest["highest_seeds"]
    trace_first, trace_second = (gamma_trace(seed, gamma, phases)
                                 for seed in (first, second))
    assert len(trace_first) == len(trace_second) == 11
    assert all(trace_first[key] == 3 * trace_second[key] for key in trace_first)
    combined = defaultdict(int)
    for factor, seed in ((1, first), (-3, second)):
        for entry in seed:
            key = (tuple(entry["metric_pair"]), entry["radical_spinor"],
                   tuple(entry["right_threeform"]))
            combined[key] += factor * entry["coefficient"]
    combined_seed = [{"metric_pair": list(pair), "radical_spinor": spinor,
                      "right_threeform": list(right), "coefficient": coefficient}
                     for (pair, spinor, right), coefficient in sorted(combined.items())
                     if coefficient]
    assert not gamma_trace(combined_seed, gamma, phases)
    first_records, second_records = (physical_records(seed, phases)
                                     for seed in (first, second))
    records = physical_records(combined_seed, phases)
    pindex = left44.pair_index()
    _, inverse = split.read_join()
    screen = []
    for source_records in (first_records, second_records, records):
        source = fixed_right_source(source_records, 101, 127, pindex, inverse)
        q8 = mrow.project(source, 8)
        screen.append({"source_support": len(source), "M_q8_support": len(q8),
                       "first_M_q8": [min(q8), *q8[min(q8)]] if q8 else None})
    assert screen[0]["first_M_q8"] == [255, -6170381811449856000, 0]
    assert screen[1]["first_M_q8"] == [255, -2056793937149952000, 0]
    assert screen[2]["M_q8_support"] == 0
    h = bridge.load_h()
    pbw = unit_api.load_pbw()
    inverse_pbw = {state: i for i, state in enumerate(pbw[0])}
    selected_columns = []
    for literal_state in (54817, 27031, 5737, 5992):
        literal_input = inverse_phys(literal_state, h)
        literal_ket = contract_operator(records, literal_input, pindex, inverse)
        unit_support, denominator, literal_images = image(
            literal_ket, h, pbw, inverse_pbw)
        selected_columns.append({"unit_input": literal_state,
                                 "split_inverse_support": len(literal_input),
                                 "contracted_split_ket_support": len(literal_ket),
                                 "unit_ket_support": unit_support,
                                 "integer_scale": denominator,
                                 "unit_Fhat_real_support": len(literal_images[0]),
                                 "unit_Fhat_imag_support": len(literal_images[1]),
                                 "selected_Fhat_row26898": [literal_images[0].get(26898, 0),
                                                                literal_images[1].get(26898, 0)],
                                 "first_Fhat_real": [min(literal_images[0]),
                                                      literal_images[0][min(literal_images[0])]]
                                 if literal_images[0] else None})
    split_control_ket = contract_operator(records, {(3, 127): Fraction(1)}, pindex, inverse)
    support, denominator, parts = image(split_control_ket, h, pbw, inverse_pbw)
    assert len(split_control_ket) == 1 and support == 64 and denominator == 1
    assert parts[0] and not parts[1]
    receipt = {
        "schema": "p06-selector-n1-44-total768-physical-frame-v1",
        "passed": True,
        "total_type768_highest_dimension": 2,
        "left_gamma_trace_rank": 1,
        "left576_highest_combination": [1, -3],
        "left576_abstract_support": len(combined_seed),
        "left576_typed_record_count": len(records),
        "native_M_screen_right101_dual127": screen,
        "selected_unit_operator_columns": selected_columns,
        "nonzero_control_split_input": [3, 127],
        "nonzero_control_split_ket_support": len(split_control_ket),
        "nonzero_control_unit_ket_support": support,
        "nonzero_control_Fhat_real_support": len(parts[0]),
        "nonzero_control_Fhat_first_real": [min(parts[0]), parts[0][min(parts[0])]],
        "scope": "The unique physical44 N1 left576×right84 total-type768 highest source is the gamma-trace-free combination seed0−3 seed1. Native split M/N and U_phys unit-Fock operator columns are kept in their typed frames. Selected rows are a bounded diagnostic, not a full selector obstruction.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (HIGHEST, LEFT, ADAPTER, PHYSICAL_ADAPTER, split.JOIN,
                                      unit_api.PBW, gamma_api.GAMMA)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
