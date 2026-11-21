#!/usr/bin/env python3
"""Exact ambient rank on two remaining h14 image-factor components."""
from __future__ import annotations

import hashlib
import itertools
import json
import struct
import sys
from fractions import Fraction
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
from p06_grade10_selected11_height_quotient_independent_v1 import rank, nullspace

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
N = int(sys.argv[2])
assert N in (3, 5, 7, 9, 11, 13)
SIGN = sys.argv[1]
assert SIGN in ("plus", "minus")
ROW_PAIRS = ((0, 296), (2452, 5259))
OUT = BASE / f"actual-image-curvature-fourform-grade10-h14-remaining-two-image-factors-n{N}-{SIGN}-rank-v1.json"
TARGET = (3, 3, 3, 1)
FACTORS = BASE / "actual-image-curvature-fourform-grade10-selected11-remaining-image-factors-v1.json"


def weights():
    receipt = json.loads(FACTORS.read_text())
    assert receipt["passed"]
    branch = receipt["branches"][SIGN]
    assert [tuple(row) for row in branch["literal_rows"][-2:]] == list(ROW_PAIRS)
    values = [factor["h14_weights"] for factor in branch["remaining_image_factors"]]
    assert len(values) == 2 and all(len(row) == 2 for row in values)
    return values


WEIGHTS = weights()


def fhat_reverse_weights():
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    inverse = {state: index for index, state in enumerate(states)}
    result = {input_state: defaultdict(int) for input_state, _ in ROW_PAIRS}
    for row_index, (input_state, output_state) in enumerate(ROW_PAIRS):
        target = inverse[output_state]
        for index, state in enumerate(states):
            j = target - starts[index]
            if not 0 <= j < sizes[index]:
                continue
            raw = matrix[offsets[index] + j]
            assert raw % 256 == 0
            coefficient = raw // 256 + (660 if index == target else 0)
            if coefficient:
                previous = result[input_state][state]
                if previous == 0:
                    previous = (0, 0)
                result[input_state][state] = tuple(previous[k] + WEIGHTS[k][row_index] * coefficient
                                                    for k in range(2))
    return {input_state: {state: value for state, value in row.items() if any(value)}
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
    denominator = __import__("math").lcm(*denominators)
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
                value = [(0, 0), (0, 0)]
                for active, coefficient in join[l].items():
                    image = bridge.physical_basis(active, R, rotor)
                    factors = [sum(weights[k] * image.get(target, 0)
                                   for target, weights in REVERSE[input_state].items())
                               for k in range(2)]
                    value = [(value[k][0] + coefficient[0] * factors[k],
                              value[k][1] + coefficient[1] * factors[k])
                             for k in range(2)]
                left_cache[key] = tuple(value)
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
                results = [[0, 0], [0, 0]]
                for input_state, input_integer in input_integers.items():
                    for (A, R), coefficient in input_integer.items():
                        x = right(r, A)
                        if x == (0, 0):
                            continue
                        graded = -1 if A.bit_count() & 1 else 1
                        for R2, step in radial(word, R).items():
                            y = left(input_state, l, R2)
                            if not any(pair != (0, 0) for pair in y):
                                continue
                            for k in range(2):
                                z = mul(x, y[k])
                                results[k][0] += coefficient * step * graded * z[0]
                                results[k][1] += coefficient * step * graded * z[1]
                value_cache[key] = tuple(tuple(pair) for pair in results)
            return value_cache[key]

        pivot_rows = []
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
                        values = [[0, 0], [0, 0]]
                        for l, x in lp.items():
                            for r, y in rp.items():
                                for k, pair in enumerate(basis(word, l, r)):
                                    z = mul(mul(x, y), pair)
                                    values[k][0] += radical_phase * z[0]
                                    values[k][1] += radical_phase * z[1]
                        if any(any(pair) for pair in values) and nonzero is None:
                            nonzero = (lshape, word, rshape, values)
                        for component in range(2):
                            vector = [values[k][component] for k in range(2)]
                            if rank(pivot_rows + [vector], 2) > len(pivot_rows):
                                pivot_rows.append(vector)
            summaries.append({"literal_rows": [list(row) for row in ROW_PAIRS],
                              "sector": "x".join(sector),
                              "raw_target_weight_columns": count,
                              "integer_input_scale": denominator,
                              "all_rows_zero": nonzero is None, "first_nonzero_raw_weight_basis": nonzero,
                              "cumulative_response_rank": len(pivot_rows)})
            print(SIGN, N, sector, count, nonzero, len(pivot_rows), flush=True)
    receipt = {
        "schema": "p06-grade10-h14-remaining-two-image-factors-ambient-rank-v1",
        "passed": True,
        "radical_degree": N,
        "literal_rows": [list(row) for row in ROW_PAIRS], "primitive_weights_for_two_remaining_factors": WEIGHTS,
        "full_pbw_reverse_by_input": {str(k): sorted(v.items()) for k, v in REVERSE.items()},
        "branch": SIGN,
        "entries": summaries,
        "complete_ambient_response_rank_on_remaining_two_factors": len(pivot_rows),
        "complete_ambient_response_kernel": [[str(x) for x in row] for row in nullspace(pivot_rows, 2)],
        "rank_witness_rows": pivot_rows,
        "scope": "Exact raw type768 ambient response rank at the indicated radical degree on the two remaining h14 components of the three-dimensional corrected raw Fhat image-factor span. The first h12-only factor has zero h14 component. Both literal h14 rows use complete PBW reverse, including 29 middle states for output5259, and common-denominator physical input normalization. Rank two excludes every additional correction-clean combination in this compact raw basis already at this degree; lower rank leaves a kernel for later sectors. No selector or complete ambient h13 claim is made without independent audit.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (physical.JOIN, split.JOIN, FACTORS, fock.PBW)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
