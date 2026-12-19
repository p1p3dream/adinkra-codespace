#!/usr/bin/env python3
"""Independent full raw type768 ambient scan for three h8 literal rows."""
from __future__ import annotations

from collections import defaultdict
from functools import lru_cache
import hashlib
import itertools
import json
from pathlib import Path
import struct
import sys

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
P06 = ROOT / "docs/11d-offshell-work/P06"
N = int(sys.argv[1])
assert N == 5
ROWS = ((0, 296), (1, 3), (1, 282))
PRODUCERS = [P06 / "actual-image-curvature-fourform-grade10-corrected3-h8-n5-row0-296-preflight-v1.json", P06 / "actual-image-curvature-fourform-grade10-corrected3-h8-n5-two-row-indexed-v1.json"]
SOURCE_AUDIT = P06 / "actual-image-curvature-fourform-grade10-corrected3-h8-input1-primal-independent-v1.json"
OUT = P06 / f"actual-image-curvature-fourform-grade10-corrected3-h8-three-rows-n5-ambient-independent-v1.json"
TARGET = (3, 3, 3, 1)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def mul(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def weight(kind, shapes, radical):
    answer = [0, 0, 0, 0]
    for representation, shape in zip(kind, shapes):
        vectors = shape[:1] if representation == "128" else shape
        for vector in vectors:
            for i, value in enumerate(spin.vw(vector)):
                answer[i] += value
        if representation == "128":
            for i, value in enumerate(spin.sw(shape[1])):
                answer[i] += value
    for index in radical:
        for i, value in enumerate(spin.sw(index)):
            answer[i] += value
    return tuple(answer)


def inversion(indices):
    count = sum(indices[i] > indices[j] for i in range(len(indices))
                for j in range(i + 1, len(indices)))
    return -1 if count & 1 else 1


@lru_cache(maxsize=300000)
def wick(word, state):
    if not word:
        return ((state, 1),)
    first = word[0]
    out = defaultdict(int)
    for middle, value in wick(word[1:], state):
        factor, next_state = split.prime_act(first, middle)
        if factor:
            out[next_state] += factor * value
    for j in range(1, len(word)):
        contraction = split.radial_b(first, word[j])
        if contraction:
            rest = word[1:j] + word[j + 1:]
            parity = -1 if (j - 1) & 1 else 1
            for next_state, value in wick(rest, state):
                out[next_state] -= parity * contraction * value
    return tuple((state, value) for state, value in sorted(out.items()) if value)


def main() -> None:
    assert not OUT.exists()
    producers = [json.loads(p.read_text()) for p in PRODUCERS]
    source_audit = json.loads(SOURCE_AUDIT.read_text())
    assert producers[0]["passed"] and producers[0]["all_sectors_zero"] and producers[0]["radical_degree"] == N
    assert producers[1]["passed"] and producers[1]["full_raw_target_weight_basis_zero"] and producers[1]["selected_rows"] == [[1,3],[1,282]]
    assert source_audit["passed"]
    pbw = fock.load_pbw()
    states, starts, sizes, offsets, matrix = pbw
    inverse_states = {state: i for i, state in enumerate(states)}
    reverse = []
    for input_state, output in ROWS:
        column = inverse_states[output]
        found = {}
        for row, state in enumerate(states):
            shift = column - starts[row]
            if 0 <= shift < sizes[row]:
                raw = matrix[offsets[row] + shift]
                assert raw % 256 == 0
                value = raw // 256 + (660 if row == column else 0)
                if value: found[state] = value
        reverse.append(found)
    assert [[list(x) for x in sorted(row.items())] for row in reverse] == [
        [[296,660]], [[3,580]], [[282,660],[297,-18],[537,-18],[549,-108],[579,54],[1059,54],[4107,36]]]

    phase = json.loads((P06 / "actual-image-curvature-fourform-grade24-h3-type768-highest.json").read_text())[
        "abstract_spinor_phase_from_physical"]
    flat = np.array(struct.unpack_from("<2048q", physical.JOIN.read_bytes(), 176),
                    dtype=np.int64).reshape(32, 32, 2)
    spin_inverse = flat[:, :, 0] + 1j * flat[:, :, 1]
    _, join = split.read_join()
    rotor = rotor_api.load_h()
    triples = {key: i for i, key in enumerate(itertools.combinations(range(9), 3))}
    pairs = metric.pair_index()
    shapes = {"44": list(itertools.combinations_with_replacement(range(9), 2)),
              "84": list(itertools.combinations(range(9), 3)),
              "128": list(itertools.product(range(9), range(16)))}
    sectors = (("44", "44"), ("44", "84"), ("84", "44"),
               ("84", "84"), ("128", "128"))

    @lru_cache(maxsize=None)
    def physical_values(kind, shape):
        out = defaultdict(complex)
        if kind == "84":
            for choice in itertools.product(*(physical.vector_numerators(v) for v in shape)):
                indices = [a for a, _ in choice]
                if len(set(indices)) != 3:
                    continue
                coefficient = inversion(indices)
                for _, value in choice:
                    coefficient *= value
                out[44 + triples[tuple(sorted(indices))]] += coefficient
        elif kind == "44":
            for (a, x), (b, y) in itertools.product(
                    physical.vector_numerators(shape[0]),
                    physical.vector_numerators(shape[1])):
                pair = tuple(sorted((a, b)))
                if pair in pairs:
                    out[pairs[pair]] += (2 if a == b else 1) * x * y
        else:
            vector, spinor = shape
            for a, x in physical.vector_numerators(vector):
                if a >= 8:
                    continue
                for alpha in range(16):
                    value = spin_inverse[16 + alpha, spinor]
                    if value:
                        out[128 + 16 * a + alpha] += phase[spinor] * x * value
        return {key: physical.gaussian(value) for key, value in out.items() if value}

    inverses = {a: morita.inverse_phys(a, rotor) for a,_ in ROWS}
    denoms = {v.denominator for inv in inverses.values() for v in inv.values()}
    assert len(denoms) == 1
    denominator = denoms.pop()
    inputs = {a: {(u,r): int(v * denominator) for (u,r),v in inv.items()}
              for a,inv in inverses.items()}
    left_cache, right_cache, basis_cache = {}, {}, {}

    def left(j, l, radial):
        key = j, l, radial
        if key not in left_cache:
            x, y = 0, 0
            for active, coefficient in join[l].items():
                physical_row = bridge.physical_basis(active, radial, rotor)
                factor = sum(v * physical_row.get(out, 0) for out,v in reverse[j].items())
                x += coefficient[0] * factor
                y += coefficient[1] * factor
            left_cache[key] = x,y
        return left_cache[key]

    def right(r, active):
        key = r, active
        if key not in right_cache:
            value = join[r].get(active ^ 255, (0, 0))
            sign = -1 if (active & 0xaa).bit_count() & 1 else 1
            right_cache[key] = sign * value[0], sign * value[1]
        return right_cache[key]

    def basis(word, l, r):
        key = word, l, r
        if key not in basis_cache:
            values = [[0, 0] for _ in ROWS]
            for j,(input_state,_) in enumerate(ROWS):
                for (active, radical), coefficient in inputs[input_state].items():
                    x = right(r, active)
                    if not any(x): continue
                    parity = -1 if active.bit_count() & 1 else 1
                    for moved, step in wick(word, radical):
                        y = left(j, l, moved)
                        z = mul(x,y)
                        values[j][0] += coefficient * step * parity * z[0]
                        values[j][1] += coefficient * step * parity * z[1]
            basis_cache[key] = [tuple(x) for x in values]
        return basis_cache[key]

    counts = []
    for sector in sectors:
        right_by_weight = defaultdict(list)
        for shape in shapes[sector[1]]:
            right_by_weight[weight((sector[1],), (shape,), ())].append(shape)
        count = 0
        for left_shape in shapes[sector[0]]:
            left_physical = physical_values(sector[0], left_shape)
            left_weight = weight((sector[0],), (left_shape,), ())
            for word in itertools.combinations(range(16), N):
                radical_weight = tuple(sum(spin.sw(s)[i] for s in word) for i in range(4))
                needed = tuple(TARGET[i] - left_weight[i] - radical_weight[i] for i in range(4))
                word_phase = math_prod(phase[s] for s in word)
                for right_shape in right_by_weight.get(needed, ()):
                    assert weight(sector, (left_shape, right_shape), word) == TARGET
                    count += 1
                    right_physical = physical_values(sector[1], right_shape)
                    values = [[0, 0] for _ in ROWS]
                    for l, lv in left_physical.items():
                        for r, rv in right_physical.items():
                            factor = mul(lv, rv)
                            for j, response in enumerate(basis(word, l, r)):
                                result = mul(factor, response)
                                values[j][0] += word_phase * result[0]
                                values[j][1] += word_phase * result[1]
                    assert not any(any(pair) for pair in values), (N, sector, left_shape, word, right_shape, values)
        counts.append(count)
        print(N, sector, count, flush=True)
    assert counts == [entry["raw_target_weight_columns"] for entry in producers[0]["entries"]]
    assert counts == producers[1]["expected_sector_counts"]
    assert sum(counts) == 186679
    result = {
        "schema": f"p06-grade10-corrected3-h8-three-rows-n{N}-ambient-independent-v1",
        "passed": True,
        "radical_degree": N,
        "literal_rows": [list(x) for x in ROWS],
        "complete_raw_target_weight_columns": sum(counts),
        "per_sector_counts": counts,
        "three_row_response_rank": 0,
        "pbw_reverse": {f"{a}-{b}": sorted(reverse[j].items()) for j,(a,b) in enumerate(ROWS)},
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (*PRODUCERS, SOURCE_AUDIT, physical.JOIN, split.JOIN, fock.PBW)},
        "scope": "Independent physical tensor, Morita inverse, Chevalley Wick and full PBW reverse replay of all raw type768 target-weight columns on three literal h8 rows. Ambient degrees separately bounded; unrestricted controls separate. No selector conclusion.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


def math_prod(values):
    result = 1
    for x in values:
        result *= x
    return result


if __name__ == "__main__":
    main()
