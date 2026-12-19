#!/usr/bin/env python3
"""Independent exact N2 replay for three N0-null primitive h3 row combinations."""
from __future__ import annotations

import hashlib
import itertools
import json
import struct
from collections import Counter, defaultdict
from pathlib import Path
from fractions import Fraction

import numpy as np

import p06_grade24_h3_type768_highest_gate as spin
import p06_grade24_h3_type768_physical_source as physical
import p06_selector_n1_44_left576_128_source_screen as metric
import p06_selector_n1_128_live_total768_unit_rows as morita
import p06_selector_split_to_unit_fock_adapter as rotor_api
import p06_selector_split_to_unit_physical_adapter_audit as bridge
import vector_grade14_transverse_scalar_coordinate_charge_dual as split
import p06_grade24_h3_f1_probe as fock

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRODUCER = BASE / "actual-image-curvature-fourform-grade8-h3-three-primitive-n0-circuits-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade8-h3-three-primitive-circuits-n2-independent-v1.json"
TARGET = (3, 3, 3, 1)
ROWS = (
    (0, ((43607, 1), (26987, 1), (26942, Fraction(-1, 2)), (15422, -1), (49982, -1)), -1),
    (0, ((50027, 1), (26987, -1), (49982, 1), (15422, -2)), -1),
    (0, ((27047, 1), (26987, -4), (27035, 1), (26942, 1)), -1),
)


def sha(path: Path) -> str:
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


def main():
    producer = json.loads(PRODUCER.read_text())
    assert producer["passed"]
    assert producer["circuits"] == [
        [[state, str(Fraction(coefficient))] for state, coefficient in circuit]
        for _, circuit, _ in ROWS
    ]
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    inverse = {state: i for i, state in enumerate(states)}
    for circuit in (item[1] for item in ROWS):
        for output, coefficient in circuit:
            target = inverse[output]
            reverse = {}
            for idx, state in enumerate(states):
                j = target - starts[idx]
                if not 0 <= j < sizes[idx]:
                    continue
                value = matrix[offsets[idx] + j]
                assert value % 256 == 0
                value = value // 256 + (660 if idx == target else 0)
                if value:
                    reverse[state] = value
            assert reverse == {output: 660}
    phase = json.loads((BASE / "actual-image-curvature-fourform-grade24-h3-type768-highest.json").read_text())[
        "abstract_spinor_phase_from_physical"]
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

    physical_cache = {}
    def getphysical(kind, shape):
        key = (kind, shape)
        if key not in physical_cache:
            physical_cache[key] = physical_values(kind, shape)
        return physical_cache[key]

    summaries = []
    sectors = (("44", "128"), ("84", "128"), ("128", "44"), ("128", "84"))
    for input_state, output_state, partner in ROWS:
        inverse = morita.inverse_phys(input_state, rotor)
        denominators = {value.denominator for value in inverse.values()}
        assert len(denominators) == 1
        denominator = denominators.pop()
        input_integer = {(a, r): int(value * denominator)
                         for (a, r), value in inverse.items()}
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
                    factor = 660 * sum(Fraction(coefficient) * image.get(output, 0)
                                       for output, coefficient in output_state)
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

        def radial(pair, R):
            key = (pair, R)
            if key not in radical_cache:
                a, b = pair
                x, t = split.prime_act(b, R)
                y, u = split.prime_act(a, t) if x else (0, R)
                z, v = split.prime_act(a, R)
                w, s = split.prime_act(b, v) if z else (0, R)
                assert not (x * y and z * w) or u == s
                step = (x * y - z * w) // 2
                assert (x * y - z * w) % 2 == 0
                radical_cache[key] = (step, u if x * y else s)
            return radical_cache[key]

        def basis(pair, l, r):
            key = (pair, l, r)
            if key not in value_cache:
                real = imaginary = 0
                for (A, R), coefficient in input_integer.items():
                    step, R2 = radial(pair, R)
                    if not step:
                        continue
                    x = right(r, A)
                    y = left(l, R2)
                    if x == (0, 0) or y == (0, 0):
                        continue
                    z = mul(x, y)
                    real += coefficient * step * z[0]
                    imaginary += coefficient * step * z[1]
                value_cache[key] = (real, imaginary)
            return value_cache[key]

        for sector in sectors:
            count = 0
            nonzero = None
            for lshape in shapes[sector[0]]:
                lp = getphysical(sector[0], lshape)
                for pair in itertools.combinations(range(16), 2):
                    radical_phase = phase[pair[0]] * phase[pair[1]]
                    for rshape in shapes[sector[1]]:
                        if weight(sector, (lshape, rshape), pair) != TARGET:
                            continue
                        count += 1
                        rp = getphysical(sector[1], rshape)
                        real = imaginary = 0
                        for l, x in lp.items():
                            for r, y in rp.items():
                                z = mul(mul(x, y), basis(pair, l, r))
                                real += radical_phase * z[0]
                                imaginary += radical_phase * z[1]
                        if real or imaginary:
                            nonzero = (lshape, pair, rshape, real, imaginary)
                            break
                    if nonzero:
                        break
                if nonzero:
                    break
            assert nonzero is None
            summaries.append({"unit_input_output": [input_state,
                              [[state, str(Fraction(coefficient))]
                               for state, coefficient in output_state]],
                              "sector": "x".join(sector),
                              "raw_target_weight_columns": count,
                              "integer_input_scale": denominator,
                              "all_rows_zero": True})
            print(input_state, sector, count, flush=True)
    assert [x["raw_target_weight_columns"] for x in summaries] == [836,1733,836,1733] * 3
    receipt = {
        "schema": "p06-grade8-h3-three-primitive-circuits-n2-independent-v1",
        "passed": True,
        "physical44_free_normalization": "diagonal 2xy, offdiagonal xy per ordered Cartesian product",
        "entries": summaries,
        "scope": "Separate exact target-weight replay of three grade8 h3 N0-null circuits using archived physical free representatives, U_phys and right Morita pairing. Zero on the raw tensor weight basis would cover every highest type768 N2 correction. It does not bind geometric target or sN0 correction.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (PRODUCER, fock.PBW, physical.JOIN, split.JOIN)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
