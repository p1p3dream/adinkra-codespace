#!/usr/bin/env python3
"""Independent exact h12 image-factor ambient row replay with Wick recurrence."""
from __future__ import annotations

import hashlib
import itertools
import json
import struct
import sys
from fractions import Fraction
from math import gcd, lcm
from collections import Counter, defaultdict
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
from p06_grade10_selected11_height_quotient_independent_v1 import nullspace

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
N = int(sys.argv[1])
SIGN = sys.argv[2]
assert N in (1, 3, 5, 7, 9, 11) and SIGN in ("plus", "minus")
VERSION = 1 if N == 1 else 2
PRODUCER = BASE / f"actual-image-curvature-fourform-grade10-h12-image-factor-n{N}-{SIGN}-preflight-v{VERSION}.json"
OUT = BASE / f"actual-image-curvature-fourform-grade10-h12-image-factor-n{N}-{SIGN}-independent-v1.json"
TARGET = (3, 3, 3, 1)
OUTPUTS = (2, 296, 386, 872, 920, 962, 1976, 2018, 32771)
H12 = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-input0-module-rank-v1.json"
BASIS = BASE / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json"
IMAGE = BASE / "actual-image-curvature-fourform-grade10-selected11-image-quotient-preflight-v1.json"


def weights():
    h12, basis, image = [json.loads(path.read_text()) for path in (H12, BASIS, IMAGE)]
    source_basis = [[Fraction(value) for value in row]
                    for row in basis["branches"][SIGN]["remaining_full38_source_basis"]]
    target_rows = [[sum(Fraction(value) * row[index]
                        for index, value in zip(h12["source_pivot_indices"], channel))
                    for row in source_basis] for channel in h12["pivot_channel_rows"]]
    witness = [[Fraction(value) for value in row]
               for row in image["branches"][SIGN]["image_witness_rows_on_selected11"]]
    relations = nullspace([[target_rows[i][j] for i in range(9)] +
                           [-witness[k][j] for k in range(3)] for j in range(11)], 12)
    assert len(relations) == 1
    values = relations[0][:9]
    denominator = lcm(*(value.denominator for value in values))
    integers = [int(value * denominator) for value in values]
    divisor = gcd(*integers)
    return [value // divisor for value in integers]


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

    producer = json.loads(PRODUCER.read_text())
    assert producer["passed"] and producer["all_sectors_zero"]
    WEIGHTS = weights()
    assert WEIGHTS == producer["primitive_weights"]
    summaries = []
    sectors = (("44", "44"), ("44", "84"), ("84", "44"), ("84", "84"), ("128", "128"))
    for input_state in (0,):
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
                    factor = 660 * sum(WEIGHTS[j] * image.get(target, 0) for j, target in enumerate(OUTPUTS))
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

        def radial(septuple, R):
            key = (septuple, R)
            if key not in radical_cache:
                radical_cache[key] = dict(wick(septuple, R))
            return radical_cache[key]

        def basis(septuple, l, r):
            key = (septuple, l, r)
            if key not in value_cache:
                real = imaginary = 0
                for (A, R), coefficient in input_integer.items():
                    x = right(r, A)
                    if x == (0, 0):
                        continue
                    graded = -1 if A.bit_count() & 1 else 1
                    for R2, step in radial(septuple, R).items():
                        y = left(l, R2)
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
                for septuple in itertools.combinations(range(16), N):
                    qw = tuple(sum(spin.sw(s)[i] for s in septuple) for i in range(4))
                    needed = tuple(TARGET[i]-lw[i]-qw[i] for i in range(4))
                    radical_phase = 1
                    for spinor in septuple: radical_phase *= phase[spinor]
                    for rshape in right_by_weight.get(needed, ()):
                        assert weight(sector, (lshape, rshape), septuple) == TARGET
                        count += 1
                        rp = getphysical(sector[1], rshape)
                        real = imaginary = 0
                        for l, x in lp.items():
                            for r, y in rp.items():
                                z = mul(mul(x, y), basis(septuple, l, r))
                                real += radical_phase * z[0]
                                imaginary += radical_phase * z[1]
                        if real or imaginary:
                            nonzero = (lshape, septuple, rshape, real, imaginary)
                            break
                    if nonzero: break
                if nonzero: break
            assert nonzero is None
            summaries.append({"unit_input": input_state, "weighted_outputs": list(OUTPUTS),
                              "sector": "x".join(sector),
                              "raw_target_weight_columns": count,
                              "integer_input_scale": denominator,
                              "all_rows_zero": True})
            print(input_state, sector, count, flush=True)
    assert [x["raw_target_weight_columns"] for x in summaries] == [
        x["raw_target_weight_columns"] for x in producer["entries"]]
    assert all(x["all_rows_zero"] for x in summaries)
    assert [(x["sector"], x["raw_target_weight_columns"], x["all_rows_zero"])
            for x in summaries] == [(x["sector"], x["raw_target_weight_columns"], True)
                                    for x in producer["entries"]]
    receipt = {
        "schema": "p06-grade10-h12-image-factor-ambient-independent-v1",
        "passed": True,
        "branch": SIGN,
        "radical_degree": N,
        "primitive_weights_reconstructed": WEIGHTS,
        "complete_raw_target_weight_columns": sum(x["raw_target_weight_columns"] for x in summaries),
        "complete_raw_target_weight_basis_zero": True,
        "physical44_free_normalization": "diagonal 2xy, offdiagonal xy per ordered Cartesian product",
        "entries": summaries,
        "scope": "Independent full raw type768 target-weight basis replay of one h12 nine-output Fhat image-factor functional at radical degree N, using physical/Morita exterior Clifford recurrence. Unrestricted positive control and other h11 degrees are separate. This is necessary correction cleanliness for the literal functional only, not a selector quotient.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (PRODUCER, H12, BASIS, IMAGE, physical.JOIN, split.JOIN)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
