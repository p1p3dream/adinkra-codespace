#!/usr/bin/env python3
"""Bounded ambient screen of corrected full21 image-factoring functional."""
from __future__ import annotations

import hashlib
import itertools
import json
import struct
import sys
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_type768_highest_gate as spin
import p06_grade24_h3_type768_physical_source as physical
import p06_selector_n1_44_left576_128_source_screen as metric
import p06_selector_n1_128_live_total768_unit_rows as morita
import p06_selector_split_to_unit_fock_adapter as rotor_api
import p06_selector_split_to_unit_physical_adapter_audit as bridge
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
N = int(sys.argv[2])
assert N in (3, 5, 7, 9, 11)
SIGN = sys.argv[1]
assert SIGN in ("plus", "minus")
ROW_PAIRS = ((0, 296), (0, 386), (0, 872), (0, 920), (0, 962),
             (0, 1976), (0, 2018), (0, 32771), (1, 282))
OUT = BASE / f"actual-image-curvature-fourform-grade10-h12-corrected-image-factor-n{N}-{SIGN}-preflight-v1.json"
TARGET = (3, 3, 3, 1)
FACTOR = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-corrected-image-factor-v1.json"


def weights():
    factor = json.loads(FACTOR.read_text())
    assert factor["passed"]
    branch = factor["branches"][SIGN]
    assert tuple(map(tuple, branch["literal_input_output_rows"])) == ROW_PAIRS
    return branch["primitive_integer_target_weights"]


WEIGHTS = weights()


def fhat_reverse_weights():
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    inverse = {state: index for index, state in enumerate(states)}
    result = {0: defaultdict(int), 1: defaultdict(int)}
    for (input_state, output_state), weight_value in zip(ROW_PAIRS, WEIGHTS):
        target = inverse[output_state]
        for index, state in enumerate(states):
            j = target - starts[index]
            if not 0 <= j < sizes[index]:
                continue
            raw = matrix[offsets[index] + j]
            assert raw % 256 == 0
            coefficient = raw // 256 + (660 if index == target else 0)
            if coefficient:
                result[input_state][state] += weight_value * coefficient
    return {input_state: {state: value for state, value in row.items() if value}
            for input_state, row in result.items()}


REVERSE = fhat_reverse_weights()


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


def main():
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
    sectors = (("44", "44"), ("44", "84"), ("84", "44"), ("84", "84"), ("128", "128"))
    inverses = {input_state: morita.inverse_phys(input_state, rotor) for input_state in REVERSE}
    denominators = {value.denominator for inverse in inverses.values() for value in inverse.values()}
    assert len(denominators) == 1
    denominator = denominators.pop()
    input_integers = {input_state: {(a, r): int(value * denominator)
                                    for (a, r), value in inverse.items()}
                      for input_state, inverse in inverses.items()}
    assert all(input_integers.values())
    if True:
        left_cache = {}
        right_cache = {}
        radical_cache = {}
        value_cache = {}

        def left(input_state, l, R):
            key = (input_state, l, R)
            if key not in left_cache:
                value = (0, 0)
                for active, coefficient in join[l].items():
                    image = bridge.physical_basis(active, R, rotor)
                    factor = sum(weight_value * image.get(target, 0)
                                 for target, weight_value in REVERSE[input_state].items())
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

        def radial(word, R):
            key = (word, R)
            if key not in radical_cache:
                radical_cache[key] = dict(wick(word, R))
            return radical_cache[key]

        def basis(word, l, r):
            key = (word, l, r)
            if key not in value_cache:
                real = imaginary = 0
                for input_state, input_integer in input_integers.items():
                    for (A, R), coefficient in input_integer.items():
                        x = right(r, A)
                        if x == (0, 0):
                            continue
                        graded = -1 if A.bit_count() & 1 else 1
                        for R2, step in radial(word, R).items():
                            y = left(input_state, l, R2)
                            if y == (0, 0):
                                continue
                            z = mul(x, y)
                            real += coefficient * step * graded * z[0]
                            imaginary += coefficient * step * graded * z[1]
                value_cache[key] = (real, imaginary)
            return value_cache[key]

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
                for word in itertools.combinations(range(16), N):
                    qw = tuple(sum(spin.sw(s)[i] for s in word) for i in range(4))
                    needed = tuple(TARGET[i]-lw[i]-qw[i] for i in range(4))
                    radical_phase = 1
                    for spinor in word: radical_phase *= phase[spinor]
                    for rshape in right_by_weight.get(needed, ()):
                        assert weight(sector, (lshape, rshape), word) == TARGET
                        count += 1
                        rp = getphysical(sector[1], rshape)
                        real = imaginary = 0
                        for l, x in lp.items():
                            for r, y in rp.items():
                                z = mul(mul(x, y), basis(word, l, r))
                                real += radical_phase * z[0]
                                imaginary += radical_phase * z[1]
                        if real or imaginary:
                            nonzero = (lshape, word, rshape, real, imaginary)
                            break
                    if nonzero: break
                if nonzero: break
            summaries.append({"literal_rows": [list(row) for row in ROW_PAIRS],
                              "sector": "x".join(sector),
                              "raw_target_weight_columns": count,
                              "integer_input_scale": denominator,
                              "all_rows_zero": nonzero is None, "first_nonzero_raw_weight_basis": nonzero})
            print(SIGN, N, sector, count, nonzero, flush=True)
    receipt = {
        "schema": "p06-grade10-h12-corrected-image-factor-ambient-preflight-v1",
        "passed": True,
        "radical_degree": N,
        "literal_rows": [list(row) for row in ROW_PAIRS], "primitive_weights": WEIGHTS,
        "full_pbw_reverse_by_input": {str(k): sorted(v.items()) for k, v in REVERSE.items()},
        "branch": SIGN,
        "entries": summaries,
        "all_sectors_zero": all(x["all_rows_zero"] for x in summaries),
        "scope": "Bounded exact raw type768 ambient scan of a corrected complete-source nine-literal-row h12 target functional factoring through the normalized-nonnull Fhat image on selected11. It includes eight input-zero rows and input1 to282 with full seven-state PBW reverse. A nonzero raw tensor hit disproves correction-clean status for this functional. This preflight does not characterize the full correction quotient, all N sectors, or selector compatibility. No unrestricted positive control or independent replay is claimed.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (physical.JOIN, split.JOIN, FACTOR, fock.PBW)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
