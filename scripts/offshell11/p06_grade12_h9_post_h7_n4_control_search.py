#!/usr/bin/env python3
"""Independent exact grade12 h7 N4 unrestricted control."""
from __future__ import annotations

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
ROW_KEY = "row0"
CONTROL_ONLY = True
ROW_ID = 0
PRODUCER = BASE / "actual-image-curvature-fourform-grade12-h9-post-h7-n4-row0-preflight.json"
WEDGE = BASE / "actual-image-selector-n4-radial-wedge-independent-audit.json"
OUT = BASE / "actual-image-curvature-fourform-grade12-h7-full-output-n4-row0-control-independent-audit.json"
TARGET = (3, 3, 3, 1)
ROWS = {"row0": (0, 2, None, 0)}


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
    producer = json.loads(PRODUCER.read_text())
    assert producer["passed"]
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
                    factor = 660 * image.get(output_state, 0)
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

        candidate_words = [(0,1,2,14),(0,1,2,4),(0,1,2,15),(0,1,14,15),(0,2,14,15),(0,1,3,14),(0,1,2,3),(0,2,3,14)]
        candidate_left = [0,9,11,52,63,84,128,138,172,194]
        candidate_right = [0,9,11,52,63,84,128,160,172,174,194]
        for word in candidate_words:
            for l in candidate_left:
                for r in candidate_right:
                    value=basis(word,l,r)
                    if value!=(0,0):
                        print('hit',word,l,r,value,'denominator',denominator,flush=True)
                        return
        print('no hit',flush=True)
        return

if __name__ == "__main__":main()
