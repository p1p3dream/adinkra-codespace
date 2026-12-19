#!/usr/bin/env python3
"""Independent weighted-spot and unrestricted-control replay of N6 rows."""
from __future__ import annotations

import hashlib
import itertools
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_type768_highest_gate as spin
import p06_grade24_h3_type768_physical_source as physical
import p06_selector_n1_128_live_total768_unit_rows as inverse_api
import p06_selector_n1_44_left576_128_source_screen as metric_api
import p06_selector_split_to_unit_physical_adapter_audit as adapter
import p06_selector_split_to_unit_fock_adapter as rotor_api
import vector_grade14_transverse_scalar_coordinate_charge_dual as split
from p06_selector_n6_radial_wedge_independent_audit import wedge

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-curvature-fourform-grade16-h7-n6-spot-independent-audit.json"
TARGET = (3, 3, 3, 1)
SECTORS = (("44", "128", 57415), ("84", "128", 110271),
           ("128", "44", 57415), ("128", "84", 110271))
ROWS = ((1, 54817, 26898, 38433, -1),
        (2, 27031, 5739, 10647, 1))


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def zadd(x, y):
    return x[0] + y[0], x[1] + y[1]


def zmul(x, y):
    return x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def zscale(x, n):
    return x[0] * n, x[1] * n


def weight(kind, shape):
    if kind == "128":
        return tuple(spin.vw(shape[0])[i] + spin.sw(shape[1])[i]
                     for i in range(4))
    return tuple(sum(spin.vw(v)[i] for v in shape) for i in range(4))


def shapes(kind):
    if kind == "44":
        return list(itertools.combinations_with_replacement(range(9), 2))
    if kind == "84":
        return list(itertools.combinations(range(9), 3))
    return list(itertools.product(range(9), range(16)))


def abstract_samples(left_kind, right_kind, total):
    selected = {0, 1, total // 4, total // 2, 3 * total // 4,
                total - 2, total - 1}
    right_by_weight = defaultdict(list)
    for shape in shapes(right_kind):
        right_by_weight[weight(right_kind, shape)].append(shape)
    result = []
    count = 0
    for left in shapes(left_kind):
        lw = weight(left_kind, left)
        for radial in itertools.combinations(range(16), 6):
            rw = tuple(sum(spin.sw(s)[i] for s in radial) for i in range(4))
            wanted = tuple(TARGET[i] - lw[i] - rw[i] for i in range(4))
            for right in right_by_weight.get(wanted, ()):
                if count in selected:
                    result.append((count, left, radial, right))
                count += 1
    assert count == total and len(result) == len(selected)
    return result


def physical_values(kind, shape, inverse_spin, phase, pair_index, triple_index):
    result = defaultdict(lambda: (0, 0))
    if kind == "44":
        for a, x in physical.vector_numerators(shape[0]):
            for b, y in physical.vector_numerators(shape[1]):
                key = tuple(sorted((a, b)))
                if key in pair_index:
                    physical_index = pair_index[key]
                    factor = 2 if a == b else 1
                    result[physical_index] = zadd(result[physical_index],
                                                   zscale(physical.gaussian(x*y), factor))
    elif kind == "84":
        for choices in itertools.product(*(physical.vector_numerators(v) for v in shape)):
            axes = [v for v, _ in choices]
            if len(set(axes)) != 3:
                continue
            inversions = sum(axes[i] > axes[j] for i in range(3)
                             for j in range(i + 1, 3))
            coefficient = 1
            for _, value in choices:
                coefficient *= value
            if inversions & 1:
                coefficient = -coefficient
            physical_index = 44 + triple_index[tuple(sorted(axes))]
            result[physical_index] = zadd(result[physical_index],
                                           physical.gaussian(coefficient))
    else:
        vector, abstract_spinor = shape
        for j, vector_coefficient in physical.vector_numerators(vector):
            if j >= 8:
                continue
            for alpha in range(16):
                spin_coefficient = inverse_spin[16+alpha, abstract_spinor]
                if spin_coefficient:
                    physical_index = 128 + 16*j + alpha
                    result[physical_index] = zadd(result[physical_index],
                        physical.gaussian(phase[abstract_spinor] * vector_coefficient * spin_coefficient))
    return {key: value for key, value in result.items() if value != (0, 0)}


def functional(left, right, radial, inverse_input, output, partner, partner_sign, join, rotor):
    total = (0, 0)
    for (active_in, radial_in), input_coefficient in inverse_input.items():
        covector = join[right].get(active_in ^ 255, (0, 0))
        if covector == (0, 0):
            continue
        covector = zscale(covector,
                          -1 if (active_in & 0xaa).bit_count() & 1 else 1)
        for radial_out, radial_coefficient in wedge(radial, radial_in):
            for active_out, left_coefficient in join[left].items():
                unit = adapter.physical_basis(active_out, radial_out, rotor)
                row = 660*(unit.get(output, 0)
                           + partner_sign*unit.get(partner, 0))
                if row:
                    total = zadd(total, zscale(zmul(covector, left_coefficient),
                                               input_coefficient*radial_coefficient*row))
    return total


def main():
    phase = json.loads((P06 / "actual-image-curvature-fourform-grade24-h3-type768-highest.json").read_text())[
        "abstract_spinor_phase_from_physical"]
    flat = np.array(struct.unpack_from("<2048q", physical.JOIN.read_bytes(), 176),
                    dtype=np.int64).reshape(32, 32, 2)
    inverse_spin = flat[:, :, 0] + 1j*flat[:, :, 1]
    pair_index = metric_api.pair_index()
    triple_index = {triple: i for i, triple in enumerate(itertools.combinations(range(9), 3))}
    rotor = rotor_api.load_h()
    _, join = split.read_join()
    entries = []
    for number, input_state, output, partner, partner_sign in ROWS:
        path = P06 / f"actual-image-curvature-fourform-grade16-h7-n6-indexed-row{number}.json"
        producer = json.loads(path.read_text())
        assert producer["passed"] and producer["full_raw_target_weight_basis_zero"]
        inverse_input = inverse_api.inverse_phys(input_state, rotor)
        sector_results = []
        for kind_left, kind_right, expected in SECTORS:
            samples = abstract_samples(kind_left, kind_right, expected)
            checked = []
            for index, left_shape, radial, right_shape in samples:
                lv = physical_values(kind_left, left_shape, inverse_spin, phase,
                                     pair_index, triple_index)
                rv = physical_values(kind_right, right_shape, inverse_spin, phase,
                                     pair_index, triple_index)
                total = (0, 0)
                for left, x in lv.items():
                    for right, y in rv.items():
                        total = zadd(total, zmul(zmul(x, y), functional(
                            left, right, radial, inverse_input, output,
                            partner, partner_sign, join, rotor)))
                for spinor in radial:
                    total = zscale(total, phase[spinor])
                assert total == (0, 0)
                checked.append(index)
            sector_results.append({"sector": f"{kind_left}x{kind_right}",
                                   "full_weight_count_recomputed": expected,
                                   "sampled_raw_weight_indices_zero": checked})
        control = producer["entries"][-1]["unrestricted_physical_tensor_positive_control"]
        value = functional(control["left_physical"], control["right_physical"],
                           tuple(control["radical_sextuple"]), inverse_input,
                           output, partner, partner_sign, join, rotor)
        assert [str(x) for x in value] == control["exact_row"] and value != (0, 0)
        entries.append({"row": number, "unit_input_output": [input_state, output],
                        "sector_spots": sector_results,
                        "unrestricted_control_replayed": [str(x) for x in value],
                        "producer_sha256": sha(path)})
    receipt = {
        "schema": "p06-grade16-h7-n6-spot-independent-audit-v1",
        "passed": True,
        "entries": entries,
        "all_sorted_radial_sextuples": 8008,
        "raw_target_weight_columns_per_row": 335372,
        "scope": "Independent weight-index enumeration and seven widely separated raw source-weight spot rows per sector, plus exact nonzero unrestricted Morita/Fhat control on each selected row. The full 335,372-column zero assertions are bound to indexed producer receipts, not independently rescanned here. W6 720-permutation normalization is separately sealed.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (physical.JOIN, split.JOIN,
                                      P06 / "actual-image-selector-n6-radial-wedge-independent-audit.json")},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), [e["unrestricted_control_replayed"] for e in entries])


if __name__ == "__main__":
    main()
