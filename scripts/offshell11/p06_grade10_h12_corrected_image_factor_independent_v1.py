#!/usr/bin/env python3
"""Independent corrected full21 h12 image-factor ambient replay."""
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
import p06_grade24_h3_f1_probe as fock

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
N = int(sys.argv[1])
SIGN = sys.argv[2]
assert N in (1, 3, 5, 7, 9, 11) and SIGN in ("plus", "minus")
PRODUCER = BASE / f"actual-image-curvature-fourform-grade10-h12-corrected-image-factor-n{N}-{SIGN}-preflight-v1.json"
OUT = BASE / f"actual-image-curvature-fourform-grade10-h12-corrected-image-factor-n{N}-{SIGN}-independent-v1.json"
TARGET = (3, 3, 3, 1)
ROWS = ((0,296),(0,386),(0,872),(0,920),(0,962),(0,1976),(0,2018),(0,32771),(1,282))
FACTOR = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-corrected-image-factor-v1.json"


def weights():
    receipt = json.loads(FACTOR.read_text())
    assert receipt["passed"]
    branch = receipt["branches"][SIGN]
    assert tuple(map(tuple,branch["literal_input_output_rows"]))==ROWS
    return branch["primitive_integer_target_weights"]


def reverse_rows(weights):
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    inverse = {state:i for i,state in enumerate(states)}
    result = {0:defaultdict(int),1:defaultdict(int)}
    for (input_state,output_state),weight_value in zip(ROWS,weights):
        target=inverse[output_state]
        for i,state in enumerate(states):
            j=target-starts[i]
            if not 0<=j<sizes[i]:
                continue
            raw=matrix[offsets[i]+j]
            assert raw%256==0
            value=raw//256+(660 if i==target else 0)
            if value:
                result[input_state][state]+=weight_value*value
    return {input_state:{state:value for state,value in row.items() if value}
            for input_state,row in result.items()}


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
    REVERSE=reverse_rows(WEIGHTS)
    assert {str(k):[list(x) for x in sorted(v.items())] for k,v in REVERSE.items()}==producer["full_pbw_reverse_by_input"]
    assert len(REVERSE[1])==7 and 282 in REVERSE[1]
    summaries = []
    sectors = (("44", "44"), ("44", "84"), ("84", "44"), ("84", "84"), ("128", "128"))
    inverses={input_state:morita.inverse_phys(input_state,rotor) for input_state in REVERSE}
    denominators={value.denominator for inverse in inverses.values() for value in inverse.values()}
    assert len(denominators)==1
    denominator=denominators.pop()
    inputs={input_state:{(a,r):int(value*denominator)
                         for (a,r),value in inverse.items()}
            for input_state,inverse in inverses.items()}
    if True:
        left_cache = {}
        right_cache = {}
        radical_cache = {}
        value_cache = {}

        def left(input_state,l, R):
            key = (input_state,l, R)
            if key not in left_cache:
                value = (0, 0)
                for active, coefficient in join[l].items():
                    image = bridge.physical_basis(active, R, rotor)
                    factor = sum(weight_value*image.get(target,0)
                                 for target,weight_value in REVERSE[input_state].items())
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
                for input_state,input_integer in inputs.items():
                    for (A, R), coefficient in input_integer.items():
                        x = right(r, A)
                        if x == (0, 0):
                            continue
                        graded = -1 if A.bit_count() & 1 else 1
                        for R2, step in radial(word, R).items():
                            y = left(input_state,l, R2)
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
            assert nonzero is None
            summaries.append({"literal_rows": [list(row) for row in ROWS],
                              "sector": "x".join(sector),
                              "raw_target_weight_columns": count,
                              "integer_input_scale": denominator,
                              "all_rows_zero": True})
            print(SIGN,N,sector,count,flush=True)
    assert [x["raw_target_weight_columns"] for x in summaries] == [
        x["raw_target_weight_columns"] for x in producer["entries"]]
    assert all(x["all_rows_zero"] for x in summaries)
    assert [(x["sector"], x["raw_target_weight_columns"], x["all_rows_zero"])
            for x in summaries] == [(x["sector"], x["raw_target_weight_columns"], True)
                                    for x in producer["entries"]]
    receipt = {
        "schema": "p06-grade10-h12-corrected-image-factor-ambient-independent-v1",
        "passed": True,
        "branch": SIGN,
        "radical_degree": N,
        "primitive_weights_reconstructed": WEIGHTS,
        "full_pbw_reverse_by_input":{str(k):sorted(v.items()) for k,v in REVERSE.items()},
        "complete_raw_target_weight_columns": sum(x["raw_target_weight_columns"] for x in summaries),
        "complete_raw_target_weight_basis_zero": True,
        "physical44_free_normalization": "diagonal 2xy, offdiagonal xy per ordered Cartesian product",
        "entries": summaries,
        "scope": "Independent full raw type768 target-weight basis replay of the corrected full21 h12 nine-literal-row Fhat image-factor functional at radical degree N. Both input0 and input1 with the complete seven-state PBW reverse for output282 are included. Unrestricted positive control and other h11 degrees are separate. This is correction cleanliness for this functional only, not the full quotient or selector.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (PRODUCER, FACTOR, fock.PBW, physical.JOIN, split.JOIN)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
