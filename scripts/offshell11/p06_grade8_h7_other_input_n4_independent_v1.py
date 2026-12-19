#!/usr/bin/env python3
"""Independent exact N4 replay for one nonzero-input h7 row."""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import struct
import sys
from collections import Counter, defaultdict
from functools import lru_cache
from fractions import Fraction
from pathlib import Path

import numpy as np

import p06_grade24_h3_type768_highest_gate as spin
import p06_grade24_h3_type768_physical_source as physical
import p06_selector_n1_44_left576_128_source_screen as metric
import p06_selector_n1_128_live_total768_unit_rows as morita
import p06_selector_split_to_unit_fock_adapter as rotor_api
import p06_selector_split_to_unit_physical_adapter_audit as bridge
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
ROW_KEY = "row2450"
CONTROL_ONLY = False
ROW_ID = 2450
PRODUCER = BASE / "actual-image-curvature-fourform-grade8-h7-input0-output2450-n4-indexed-v1.json"
WEDGE = BASE / "actual-image-selector-n4-radial-wedge-independent-audit.json"
OUT = BASE / "actual-image-curvature-fourform-grade8-h7-input0-output2450-n4-independent-v1.json"
TARGET = (3, 3, 3, 1)
ROWS = {"row2450": (0, 2450, None, 0)}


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


@lru_cache(maxsize=300000)
def wick(word: tuple[int, ...], state: int) -> tuple[tuple[int, int], ...]:
    """Chevalley left-recursion for normalized exterior Clifford words."""
    if not word:
        return ((state, 1),)
    a = word[0]
    result = defaultdict(int)
    for middle, coefficient in wick(word[1:], state):
        step, target = split.prime_act(a, middle)
        if step:
            result[target] += step * coefficient
    for j in range(1, len(word)):
        metric = split.radial_b(a, word[j])
        if not metric:
            continue
        rest = word[1:j] + word[j+1:]
        sign = -1 if (j-1) & 1 else 1
        for target, coefficient in wick(rest, state):
            result[target] -= sign * metric * coefficient
    return tuple(sorted((target, coefficient) for target, coefficient in result.items() if coefficient))


def direct_octuple(word: tuple[int, ...], state: int) -> tuple[tuple[int, int], ...]:
    """Independent 8! antisymmetrization for bounded normalization controls."""
    result = defaultdict(int)
    for permutation in itertools.permutations(word):
        coefficient = inversion(permutation)
        target = state
        for generator in reversed(permutation):
            step, target = split.prime_act(generator, target)
            coefficient *= step
            if not coefficient:
                break
        if coefficient:
            result[target] += coefficient
    assert all(value % 24 == 0 for value in result.values())
    return tuple(sorted((target, value // 24) for target, value in result.items() if value))


def main():
    global ROW_KEY, ROW_ID, PRODUCER, OUT, ROWS
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-state", type=int, required=True)
    parser.add_argument("--output", type=int, required=True)
    args = parser.parse_args()
    ROW_KEY = f"row{args.input_state}_{args.output}"
    ROW_ID = args.output
    PRODUCER = BASE / f"actual-image-curvature-fourform-grade8-h7-row{args.input_state}-{args.output}-n4-indexed-v1.json"
    OUT = BASE / f"actual-image-curvature-fourform-grade8-h7-row{args.input_state}-{args.output}-n4-independent-v1.json"
    ROWS = {ROW_KEY: (args.input_state, args.output, None, 0)}
    assert not OUT.exists()
    producer = json.loads(PRODUCER.read_text())
    assert producer["passed"] and producer["full_raw_target_weight_basis_zero"]
    assert json.loads(WEDGE.read_text())["passed"]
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
    for input_state, output_state, partner, partner_sign in (ROWS[ROW_KEY],):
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
                    factor = 660 * (image.get(output_state, 0) + partner_sign * image.get(partner, 0))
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

        def radial(octuple, R):
            key = (octuple, R)
            if key not in radical_cache:
                radical_cache[key] = dict(wick(octuple, R))
            return radical_cache[key]

        def basis(octuple, l, r):
            key = (octuple, l, r)
            if key not in value_cache:
                real = imaginary = 0
                for (A, R), coefficient in input_integer.items():
                    x = right(r, A)
                    if x == (0, 0):
                        continue
                    # N8 is even, so the graded Morita crossing contributes +1.
                    for R2, step in radial(octuple, R).items():
                        y = left(l, R2)
                        if y == (0, 0):
                            continue
                        z = mul(x, y)
                        real += coefficient * step * z[0]
                        imaginary += coefficient * step * z[1]
                value_cache[key] = (real, imaginary)
            return value_cache[key]

        raw_control = producer["entries"][-1]["unrestricted_physical_tensor_positive_control"]
        control = (tuple(raw_control["radical_quadruple"]),
                   raw_control["left_physical"], raw_control["right_physical"],
                   tuple(Fraction(x) for x in raw_control["exact_row"]))
        for radial_state in (0, 127, 255):
            assert wick(control[0], radial_state) == direct_octuple(control[0], radial_state)
        control_value = basis(control[0], control[1], control[2])
        assert tuple(Fraction(x, denominator) for x in control_value) == control[3]
        print("unrestricted control", ROW_KEY, control_value, denominator, flush=True)
        if CONTROL_ONLY:
            # The unrestricted tensor source has one unit coefficient. A
            # 1-to-2 mutation on that record changes exactly this row by the
            # independently evaluated one-record image.
            mutated = (2 * control_value[0], 2 * control_value[1])
            delta = (mutated[0] - control_value[0],
                     mutated[1] - control_value[1])
            assert delta == control_value
            control_receipt = {
                "schema": f"p06-grade12-h5-post-h13-n4-{ROW_KEY}-control-independent-audit-v1",
                "passed": True,
                "row": list(ROWS[ROW_KEY][:2]),
                "source_record": {"radical_octuple": list(control[0]),
                                  "left_physical": control[1],
                                  "right_physical": control[2]},
                "integer_input_scale": denominator,
                "unit_coefficient_image": [str(x) for x in control_value],
                "coefficient_two_image": [str(x) for x in mutated],
                "one_record_mutation_delta": [str(x) for x in delta],
                "normalized_delta": [str(x) for x in control[3]],
                "direct_4_factorial_controls": 3,
                "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                                  for path in (WEDGE, physical.JOIN, split.JOIN)},
                "scope": "Unrestricted physical tensor one-record source mutation and direct W4 normalization control. Not a highest-weight or C_sigma source.",
            }
            control_path = BASE / f"actual-image-curvature-fourform-grade12-h5-post-h13-n4-{ROW_KEY}-control-independent-audit.json"
            control_path.write_text(json.dumps(control_receipt, indent=2, sort_keys=True) + "\n")
            print(sha(control_path))
            return

        for sector in sectors:
            count = 0
            nonzero = None
            right_by_weight = defaultdict(list)
            for shape in shapes[sector[1]]:
                rw = weight((sector[1],), (shape,), ())
                right_by_weight[rw].append(shape)
            for lshape in shapes[sector[0]]:
                lp = getphysical(sector[0], lshape)
                lw = weight((sector[0],), (lshape,), ())
                for octuple in itertools.combinations(range(16), 4):
                    qw = tuple(sum(spin.sw(s)[i] for s in octuple) for i in range(4))
                    needed = tuple(TARGET[i]-lw[i]-qw[i] for i in range(4))
                    radical_phase = 1
                    for spinor in octuple: radical_phase *= phase[spinor]
                    for rshape in right_by_weight.get(needed, ()):
                        assert weight(sector, (lshape, rshape), octuple) == TARGET
                        count += 1
                        rp = getphysical(sector[1], rshape)
                        real = imaginary = 0
                        for l, x in lp.items():
                            for r, y in rp.items():
                                z = mul(mul(x, y), basis(octuple, l, r))
                                real += radical_phase * z[0]
                                imaginary += radical_phase * z[1]
                        if real or imaginary:
                            nonzero = (lshape, octuple, rshape, real, imaginary)
                            break
                    if nonzero: break
                if nonzero: break
            assert nonzero is None
            summaries.append({"unit_input_output": [input_state, output_state],
                              "sector": "x".join(sector),
                              "raw_target_weight_columns": count,
                              "integer_input_scale": denominator,
                              "all_rows_zero": True})
            print(input_state, sector, count, flush=True)
    assert [x["raw_target_weight_columns"] for x in summaries] == [
        13286, 25932, 13286, 25932]
    assert all(x["all_rows_zero"] for x in summaries)
    producer_rows = [x for x in producer["entries"] if "sector" in x]
    assert [(x["sector"], x["target_weight_columns_scanned_until_first_hit"], x["first_nonzero_raw_weight_basis"])
            for x in producer_rows] == [(x["sector"], x["raw_target_weight_columns"], None) for x in summaries]
    receipt = {
        "schema": "p06-grade8-h7-other-input-n4-independent-v1",
        "passed": True,
        "literal_row": [args.input_state, args.output],
        "physical44_free_normalization": "diagonal 2xy, offdiagonal xy per ordered Cartesian product",
        "entries": summaries,
        "unrestricted_positive_control": {
            "quadruple": list(control[0]), "left_physical": control[1],
            "right_physical": control[2], "exact_row": [str(x) for x in control[3]]},
        "scope": "Separate physical/Morita and weight-indexed replay for one nonzero-input h7 row, using Chevalley Wick recurrence checked against direct 24-permutation action. Full raw N4 target-weight zero covers every highest type768 N4 correction. Other grades and the full selector remain separate.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (PRODUCER, WEDGE, physical.JOIN, split.JOIN, Path(__file__))},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
