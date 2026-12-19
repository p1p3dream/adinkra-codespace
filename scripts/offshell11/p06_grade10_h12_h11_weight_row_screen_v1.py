#!/usr/bin/env python3
"""Bounded exact h12 ambient h11 target-weight row screen with Wick recurrence."""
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

import p06_grade24_h3_type768_highest_gate as spin
import p06_grade24_h3_type768_physical_source as physical
import p06_selector_n1_44_left576_128_source_screen as metric
import p06_selector_n1_128_live_total768_unit_rows as morita
import p06_selector_split_to_unit_fock_adapter as rotor_api
import p06_selector_split_to_unit_physical_adapter_audit as bridge
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
N = int(sys.argv[1]) if len(sys.argv) > 1 else 1
assert N in (1, 3, 5, 7, 9, 11)
OUTPUT = int(sys.argv[2]) if len(sys.argv) > 2 else 2
assert OUTPUT in (2, 32771)
OUT = BASE / f"actual-image-curvature-fourform-grade10-h12-h11-n{N}-row0-{OUTPUT}-screen-v1.json"
TARGET = (3, 3, 3, 1)
ROWS = ((0, OUTPUT),)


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
    for input_state, output_state in ROWS:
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

        def radial(word, R):
            key = (word, R)
            if key not in radical_cache:
                radical_cache[key] = dict(wick(word, R))
            return radical_cache[key]

        def basis(word, l, r):
            key = (word, l, r)
            if key not in value_cache:
                real = imaginary = 0
                for (A, R), coefficient in input_integer.items():
                    x = right(r, A)
                    if x == (0, 0):
                        continue
                    graded = -1 if A.bit_count() & 1 else 1
                    for R2, step in radial(word, R).items():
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
            summaries.append({"unit_input_output": [input_state, output_state],
                              "sector": "x".join(sector),
                              "raw_target_weight_columns": count,
                              "integer_input_scale": denominator,
                              "all_rows_zero": nonzero is None, "first_nonzero_raw_weight_basis": nonzero})
            print(input_state, OUTPUT, N, sector, count, nonzero, flush=True)
    receipt = {
        "schema": "p06-grade10-h12-h11-raw-weight-row-screen-v1",
        "passed": True,
        "radical_degree": N,
        "unit_input_output": [0, OUTPUT],
        "entries": summaries,
        "all_sectors_zero": all(x["all_rows_zero"] for x in summaries),
        "scope": "Bounded exact raw type768 target-weight scan on one literal row. A nonzero raw tensor witness means this selected row is not correction-clean at this N. Zero in all sectors would require independent replay and positive control before selector use.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (physical.JOIN, split.JOIN)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
