#!/usr/bin/env python3
"""Exact native-split extreme-charge preflight for one hook-parent form coefficient."""

import hashlib
import json
from collections import defaultdict
from pathlib import Path

import direct_splitting_coupled_vector_320_source_spinor_factor_physical_v1 as source_frame
import p06_grade24_h3_type768_highest_gate as spinor
import vector_grade14_strict_source_m_row_exact as charge
import vector_grade14_strict_source_q_screen as modular_charge
import vector_grade14_transverse_scalar_coordinate_charge_dual as split
from certify_hook429_k2_active_factor_v1 import physical_even_options


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
SECTION = BASE / 'hook429_degree02_form_leading_section_v1.json'
SOURCE = OLD / 'coupled_vector_320_full_scalar_source_k2_v1.json'
FRAME = OLD / 'coupled_vector_320_transverse_form_frame_join_v1.json'
CONTROL = BASE / 'hook429_degree02_l330_primitive_export_v1.json'
OUT = BASE / 'hook429_degree02_form_head_extreme_source_preflight_v1.json'
EXTERNAL = (0, 2, 4, 6)
DUAL = 63


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def gaussian(value):
    value = complex(value)
    assert value.real == int(value.real) and value.imag == int(value.imag)
    return int(value.real), int(value.imag)


def multiply(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def source_at_dual(records, inverse):
    out = defaultdict(lambda: [0, 0])
    for physical, i, j, real, imaginary in records:
        coefficient = real, imaginary
        first, middle = split.prime_act(j, DUAL)
        second, target = split.prime_act(i, middle) if first else (0, 0)
        steps = []
        if second:
            steps.append((first * second, target))
        contraction = split.radial_b(i, j)
        if contraction:
            steps.append((-contraction, DUAL))
        for scale, radical in steps:
            for active, active_coefficient in inverse[physical].items():
                value = multiply(coefficient, active_coefficient)
                cell = out[(active << 8) | radical]
                cell[0] += scale * value[0]
                cell[1] += scale * value[1]
    return {key: tuple(value) for key, value in out.items()
            if value != [0, 0]}


def twice_q(vector):
    out = defaultdict(lambda: [0, 0])
    for key, value in vector.items():
        active, radical = key >> 8, key & 255
        for a in range(16):
            coefficient = -split.radial_b(a, 15 - a)
            left, new_active = split.prime_act(15 - a, active)
            right, new_radical = split.prime_act(a, radical)
            cell = out[(new_active << 8) | new_radical]
            cell[0] += coefficient * left * right * value[0]
            cell[1] += coefficient * left * right * value[1]
    return {key: tuple(value) for key, value in out.items()
            if value != [0, 0]}


def main():
    section = json.loads(SECTION.read_text())
    source = json.loads(SOURCE.read_text())
    frame = json.loads(FRAME.read_text())
    control = json.loads(CONTROL.read_text())
    assert all(row['passed'] for row in (section, source, frame, control))
    coefficients = {}
    for col in (7, 13, 14, 16):
        parts = [section['source_gaussian_integers_by_s_power'][power][col]
                 for power in range(3)]
        assert all(not part[1] for part in parts)
        coefficients[col] = sum(part[0] for part in parts)
    assert all(coefficients.values())
    options = physical_even_options(frame)
    phases, _ = spinor.phase_adapter(spinor.read_gamma())
    rows = defaultdict(lambda: [0, 0])
    for col, scalar in coefficients.items():
        for kind, axes, physical_kind, physical_axes, radical, value in (
                source['blocks'][col - 7]['primitive_coefficients']):
            assert kind == 'form' and len(radical) == 2
            external = source_frame.exterior_numerators('form', tuple(axes))
            external_coefficient = external.get(EXTERNAL, 0)
            if not external_coefficient:
                continue
            scale = 2 if physical_kind == '44' else 1
            first = gaussian(scalar * value * phases[radical[0]] *
                             phases[radical[1]] * scale * external_coefficient)
            for physical, physical_coefficient in options(
                    physical_kind, tuple(physical_axes)):
                result = multiply(first, gaussian(physical_coefficient))
                cell = rows[(physical, *radical)]
                cell[0] += result[0]
                cell[1] += result[1]
    records = [(physical, i, j, *value)
               for (physical, i, j), value in sorted(rows.items())
               if value != [0, 0]]
    assert len(records) == 512
    _, inverse = split.read_join()
    unit_source = source_at_dual(records, inverse)
    assert len(unit_source) == 172
    extreme = charge.project(unit_source, 8)
    assert len(extreme) == 128
    anchor = 65280
    assert extreme[anchor] == (112132451340819615667728678912000, 0)
    twice = twice_q(extreme)
    assert twice_q(twice) == {
        key: (256 * value[0], 256 * value[1])
        for key, value in extreme.items()}
    sign_lines = {}
    for sign in (-1, 1):
        projection = {}
        for key in extreme.keys() | twice.keys():
            a = extreme.get(key, (0, 0))
            b = twice.get(key, (0, 0))
            value = 16 * a[0] + sign * b[0], 16 * a[1] + sign * b[1]
            if value != (0, 0):
                projection[key] = value
        assert len(projection) == 256
        sign_lines[str(sign)] = len(projection)
    scalar_records = [(physical, a, b, real, imaginary)
                      for a, b, physical, real, imaginary in control['records']]
    scalar_source = source_at_dual(scalar_records, inverse)
    assert len(scalar_source) == 60
    assert not charge.project(scalar_source, 8)
    modular_checks = {}
    for prime, imaginary_unit in ((65521, 24297), (65537, 256)):
        assert imaginary_unit * imaginary_unit % prime == prime - 1
        modular_charge.P = prime
        modular_charge.I = imaginary_unit
        modular_charge.INV2 = pow(2, -1, prime)
        source_mod = {key: (value[0] + imaginary_unit * value[1]) % prime
                      for key, value in unit_source.items()}
        actual_mod = modular_charge.q_project(source_mod, 8)
        denominator_inverse = pow(pow(4, 8, prime), -1, prime)
        expected_mod = {
            key: ((value[0] + imaginary_unit * value[1]) * denominator_inverse) % prime
            for key, value in extreme.items()}
        expected_mod = {key: value for key, value in expected_mod.items() if value}
        assert actual_mod == expected_mod
        control_mod = {key: (value[0] + imaginary_unit * value[1]) % prime
                       for key, value in scalar_source.items()}
        assert not modular_charge.q_project(control_mod, 8)
        modular_checks[str(prime)] = len(actual_mod)
    mutated = list(records)
    first = mutated[0]
    mutated[0] = (*first[:3], first[3] + 1, first[4])
    assert charge.project(source_at_dual(mutated, inverse), 8) != extreme
    report = {
        'schema': 'hook429_degree02_form_head_extreme_source_preflight_v1',
        'passed': True,
        'momentum': 'p=v1+w1, s=1',
        'external_fourform_coordinate': list(EXTERNAL),
        'right_radical_fock_column': DUAL,
        'full_polynomial_old_fourform_coefficients_at_s1': [
            [col, coefficients[col]] for col in sorted(coefficients)],
        'physical_radical_twoform_records': len(records),
        'unit_split_source_support': len(unit_source),
        'extreme_q_squared_64_support': len(extreme),
        'extreme_anchor': [anchor, *extreme[anchor]],
        'twice_q_squared_equals_256_on_extreme': True,
        'both_q_sign_lines_nonzero_support': sign_lines,
        'known_scalar_control_source_support': len(scalar_source),
        'known_scalar_control_extreme_support': 0,
        'independent_modular_q_projector_support_by_prime': modular_checks,
        'single_record_mutation_detected': True,
        'boundary': 'Exact one-component, one-right-column native-split q-spectral preflight. Nonzero q-squared=64 support is not a nonzero M_plus or M_minus residual: each rank-one M branch further applies A plus or minus 3960. N_old, full source membership, intrinsic Fhat image and irreducibility remain open.',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in
                         (SECTION, SOURCE, FRAME, CONTROL, split.JOIN,
                          Path(source_frame.__file__), Path(spinor.__file__),
                          Path(charge.__file__), Path(modular_charge.__file__),
                          Path(split.__file__),
                          Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'extreme_support': len(extreme),
                      'scalar_control_extreme_support': 0}))


if __name__ == '__main__':
    main()
