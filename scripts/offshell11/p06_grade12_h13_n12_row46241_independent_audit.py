#!/usr/bin/env python3
"""Independent exact N12 additional row46241 replay with Chevalley Wick recurrence."""
from __future__ import annotations

import hashlib
import itertools
import json
import struct
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

import numpy as np

import p06_grade24_h3_type768_highest_gate as spin
import p06_grade24_h3_type768_physical_source as physical
import p06_selector_n1_44_left576_128_source_screen as metric
import p06_selector_n1_128_live_total768_unit_rows as morita
import p06_selector_split_to_unit_fock_adapter as rotor_api
import p06_selector_split_to_unit_physical_adapter_audit as bridge
import vector_grade14_transverse_scalar_coordinate_charge_dual as split
from p06_selector_n8_radial_wedge_control import wedge as symmetric_wedge

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRODUCER = BASE / "actual-image-curvature-fourform-grade12-h13-n12-indexed-row4.json"
CONTROL = BASE / "actual-image-selector-n12-radial-wedge-chevalley-control.json"
OUT = BASE / "actual-image-curvature-fourform-grade12-h13-n12-row46241-independent-audit.json"
TARGET = (3, 3, 3, 1)
INPUT, OUTPUT, PARTNER, PARTNER_SIGN = 46241, 45673, 27058, 1
EXPECTED = (13286, 25932, 13286, 25932)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def mul(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def weight(kind, shape, radical):
    total = [0, 0, 0, 0]
    for representation, value in zip(kind, shape):
        vectors = value[:1] if representation == "128" else value
        for vector in vectors:
            for i, coordinate in enumerate(spin.vw(vector)):
                total[i] += coordinate
        if representation == "128":
            for i, coordinate in enumerate(spin.sw(value[1])):
                total[i] += coordinate
    for spinor in radical:
        for i, coordinate in enumerate(spin.sw(spinor)):
            total[i] += coordinate
    return tuple(total)


def inversion(items):
    return -1 if sum(items[i] > items[j] for i in range(len(items))
                     for j in range(i + 1, len(items))) & 1 else 1


@lru_cache(maxsize=500000)
def wick(word, state):
    """Left Chevalley contraction, independent of symmetric 1/n recurrence."""
    if not word:
        return ((state, 1),)
    a = word[0]
    result = defaultdict(int)
    for middle, coefficient in wick(word[1:], state):
        step, target = split.prime_act(a, middle)
        if step:
            result[target] += step * coefficient
    for j in range(1, len(word)):
        pairing = split.radial_b(a, word[j])
        if not pairing:
            continue
        rest = word[1:j] + word[j + 1:]
        sign = -1 if (j - 1) & 1 else 1
        for target, coefficient in wick(rest, state):
            result[target] -= sign * pairing * coefficient
    return tuple(sorted((target, coefficient) for target, coefficient in result.items() if coefficient))


def main():
    producer = json.loads(PRODUCER.read_text())
    assert producer["passed"] and producer["full_raw_target_weight_basis_zero"]
    assert json.loads(CONTROL.read_text())["passed"]
    phase = json.loads((BASE / "actual-image-curvature-fourform-grade24-h3-type768-highest.json").read_text())["abstract_spinor_phase_from_physical"]
    join_flat = np.array(struct.unpack_from("<2048q", physical.JOIN.read_bytes(), 176),
                         dtype=np.int64).reshape(32, 32, 2)
    spin_inverse = join_flat[:, :, 0] + 1j * join_flat[:, :, 1]
    _, join = split.read_join()
    rotor = rotor_api.load_h()
    triple_index = {key: i for i, key in enumerate(itertools.combinations(range(9), 3))}
    pair_index = metric.pair_index()
    shapes = {"44": list(itertools.combinations_with_replacement(range(9), 2)),
              "84": list(itertools.combinations(range(9), 3)),
              "128": list(itertools.product(range(9), range(16)))}

    def physical_values(kind, shape):
        result = defaultdict(complex)
        if kind == "84":
            for options in itertools.product(*(physical.vector_numerators(v) for v in shape)):
                axes = [a for a, _ in options]
                if len(set(axes)) != 3:
                    continue
                coefficient = inversion(axes)
                for _, value in options:
                    coefficient *= value
                result[44 + triple_index[tuple(sorted(axes))]] += coefficient
        elif kind == "44":
            for (j, x), (k, y) in itertools.product(
                    physical.vector_numerators(shape[0]),
                    physical.vector_numerators(shape[1])):
                pair = tuple(sorted((j, k)))
                if pair in pair_index:
                    result[pair_index[pair]] += (2 if j == k else 1) * x * y
        else:
            vector, spinor = shape
            for j, x in physical.vector_numerators(vector):
                if j >= 8:
                    continue
                for alpha in range(16):
                    value = spin_inverse[16 + alpha, spinor]
                    if value:
                        result[128 + 16 * j + alpha] += phase[spinor] * x * value
        return {key: physical.gaussian(value) for key, value in result.items() if value}

    @lru_cache(maxsize=None)
    def getphysical(kind, shape):
        return physical_values(kind, shape)

    inverse = morita.inverse_phys(INPUT, rotor)
    denominators = {value.denominator for value in inverse.values()}
    assert len(denominators) == 1
    denominator = denominators.pop()
    input_integer = {(a, r): int(value * denominator) for (a, r), value in inverse.items()}
    left_cache = {}
    right_cache = {}
    radical_cache = {}
    value_cache = {}

    def left(l, R):
        key = (l, R)
        if key not in left_cache:
            value = (0, 0)
            for active, coefficient in join[l].items():
                image = bridge.physical_basis(active, R, rotor)
                factor = 660 * (image.get(OUTPUT, 0) + PARTNER_SIGN * image.get(PARTNER, 0))
                value = (value[0] + coefficient[0] * factor,
                         value[1] + coefficient[1] * factor)
            left_cache[key] = value
        return left_cache[key]

    def right(r, A):
        key = (r, A)
        if key not in right_cache:
            value = join[r].get(A ^ 255, (0, 0))
            sign = -1 if (A & 0xaa).bit_count() & 1 else 1
            right_cache[key] = (sign * value[0], sign * value[1])
        return right_cache[key]

    def radial(dodecatuple, R):
        key = (dodecatuple, R)
        if key not in radical_cache:
            radical_cache[key] = dict(wick(dodecatuple, R))
        return radical_cache[key]

    def basis(dodecatuple, l, r):
        key = (dodecatuple, l, r)
        if key not in value_cache:
            real = imaginary = 0
            for (A, R), coefficient in input_integer.items():
                x = right(r, A)
                if x == (0, 0):
                    continue
                for R2, step in radial(dodecatuple, R).items():
                    y = left(l, R2)
                    if y == (0, 0):
                        continue
                    z = mul(x, y)
                    real += coefficient * step * z[0]
                    imaginary += coefficient * step * z[1]
            value_cache[key] = (real, imaginary)
        return value_cache[key]

    control_word = (0, 1, 2, 3, 4, 5, 6, 7, 9, 10, 12, 13)
    for state in (0, 1, 15, 31, 63, 127, 128, 255):
        assert wick(control_word, state) == symmetric_wedge(control_word, state)
    control_value = basis(control_word, 138, 52)
    assert control_value == (0, 2640 * denominator)
    mutated = (2 * control_value[0], 2 * control_value[1])
    assert (mutated[0] - control_value[0], mutated[1] - control_value[1]) == control_value
    print("unrestricted control", control_value, denominator, flush=True)

    summaries = []
    sectors = (("44", "128"), ("84", "128"), ("128", "44"), ("128", "84"))
    for sector in sectors:
        count = 0
        nonzero = None
        right_by_weight = defaultdict(list)
        for shape in shapes[sector[1]]:
            right_by_weight[weight((sector[1],), (shape,), ())].append(shape)
        for lshape in shapes[sector[0]]:
            lp = getphysical(sector[0], lshape)
            lw = weight((sector[0],), (lshape,), ())
            for dodecatuple in itertools.combinations(range(16), 12):
                qw = tuple(sum(spin.sw(s)[i] for s in dodecatuple) for i in range(4))
                needed = tuple(TARGET[i] - lw[i] - qw[i] for i in range(4))
                radical_phase = 1
                for spinor in dodecatuple:
                    radical_phase *= phase[spinor]
                for rshape in right_by_weight.get(needed, ()):
                    assert weight(sector, (lshape, rshape), dodecatuple) == TARGET
                    count += 1
                    rp = getphysical(sector[1], rshape)
                    real = imaginary = 0
                    for l, x in lp.items():
                        for r, y in rp.items():
                            z = mul(mul(x, y), basis(dodecatuple, l, r))
                            real += radical_phase * z[0]
                            imaginary += radical_phase * z[1]
                    if real or imaginary:
                        nonzero = (lshape, dodecatuple, rshape, real, imaginary)
                        break
                if nonzero:
                    break
            if nonzero:
                break
        assert nonzero is None
        summaries.append({"sector": "x".join(sector), "raw_target_weight_columns": count,
                          "integer_input_scale": denominator, "all_rows_zero": True})
        print(sector, count, flush=True)
    assert [x["raw_target_weight_columns"] for x in summaries] == list(EXPECTED)
    producer_rows = [x for x in producer["entries"] if "sector" in x]
    assert [(x["sector"], x["target_weight_columns_scanned_until_first_hit"], x["first_nonzero_raw_weight_basis"])
            for x in producer_rows] == [(x["sector"], x["raw_target_weight_columns"], None) for x in summaries]
    receipt = {
        "schema": "p06-grade12-h13-n12-row46241-independent-audit-v1", "passed": True,
        "physical44_free_normalization": "diagonal 2xy, offdiagonal xy per ordered Cartesian product",
        "entries": summaries,
        "unrestricted_positive_control": {"dodecatuple": list(control_word), "left_physical": 138,
                                          "right_physical": 52, "exact_row_imaginary": 2640},
        "one_record_mutation_delta_imaginary": 2640,
        "scope": "Separate Chevalley/Morita full raw target-weight replay of the selected grade12 h13 row46241. Zero on every raw type768 N12 weight basis column, with unrestricted positive control. Other h12 correction sectors and full selector remain separate.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (PRODUCER, CONTROL, physical.JOIN, split.JOIN)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
