#!/usr/bin/env python3
"""Independent exact N3 target-weight row replay in the physical split frame."""
from __future__ import annotations

import hashlib
import itertools
import json
import struct
import sys
from collections import Counter, defaultdict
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
ROW_KEY = sys.argv[1] if len(sys.argv) > 1 else "first"
assert ROW_KEY in ("first", "second")
PRODUCER = BASE / f"actual-image-selector-grade14-h4-n3-{ROW_KEY}-raw.json"
WEDGE = BASE / "actual-image-selector-n3-radical-wedge-independent-audit.json"
OUT = BASE / f"actual-image-selector-grade14-h4-n3-{ROW_KEY}-raw-independent-audit.json"
TARGET = (3, 3, 3, 1)
ROWS = {"first": (6169, 5739, 10647, 1),
        "second": (46241, 27058, 45673, 1)}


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
    producer = json.loads(PRODUCER.read_text()) if PRODUCER.exists() else None
    if producer is not None: assert producer["passed"]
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
    sectors = (("44", "44"), ("44", "84"), ("84", "44"), ("84", "84"), ("128", "128"))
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

        def radial(triple, R):
            key = (triple, R)
            if key not in radical_cache:
                # Independent six-permutation exterior action, not radial_w3.
                outputs = defaultdict(int)
                for permutation in itertools.permutations(triple):
                    coefficient = inversion(permutation)
                    state = R
                    for a in reversed(permutation):
                        step, state = split.prime_act(a, state)
                        coefficient *= step
                        if not coefficient:
                            break
                    if coefficient:
                        outputs[state] += coefficient
                assert all(value % 6 == 0 for value in outputs.values())
                radical_cache[key] = {state: value // 6 for state, value in outputs.items() if value}
            return radical_cache[key]

        def basis(triple, l, r):
            key = (triple, l, r)
            if key not in value_cache:
                real = imaginary = 0
                for (A, R), coefficient in input_integer.items():
                    x = right(r, A)
                    if x == (0, 0):
                        continue
                    graded = -1 if A.bit_count() & 1 else 1
                    for R2, step in radial(triple, R).items():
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
            for lshape in shapes[sector[0]]:
                lp = getphysical(sector[0], lshape)
                for triple in itertools.combinations(range(16), 3):
                    radical_phase = phase[triple[0]] * phase[triple[1]] * phase[triple[2]]
                    for rshape in shapes[sector[1]]:
                        if weight(sector, (lshape, rshape), triple) != TARGET:
                            continue
                        count += 1
                        rp = getphysical(sector[1], rshape)
                        real = imaginary = 0
                        for l, x in lp.items():
                            for r, y in rp.items():
                                z = mul(mul(x, y), basis(triple, l, r))
                                real += radical_phase * z[0]
                                imaginary += radical_phase * z[1]
                        if real or imaginary:
                            nonzero = (lshape, triple, rshape, real, imaginary)
                            break
                    if nonzero:
                        break
                if nonzero:
                    break
            assert nonzero is None
            summaries.append({"unit_input_output": [input_state, output_state],
                              "sector": "x".join(sector),
                              "raw_target_weight_columns": count,
                              "integer_input_scale": denominator,
                              "all_rows_zero": True})
            print(input_state, sector, count, flush=True)
    assert [x["raw_target_weight_columns"] for x in summaries] == [
        1197, 2447, 2447, 4791, 13602]
    assert all(x["all_rows_zero"] for x in summaries)
    if producer is not None:
        producer_rows = [x for x in producer["entries"] if "sector" in x]
        assert [(x["sector"], x["target_weight_columns_scanned_until_first_hit"], x["first_nonzero_raw_weight_basis"])
                for x in producer_rows] == [(x["sector"], x["raw_target_weight_columns"], None) for x in summaries]
    receipt = {
        "schema": f"p06-selector-grade14-h4-n3-{ROW_KEY}-raw-independent-audit-v1",
        "passed": True,
        "physical44_free_normalization": "diagonal 2xy, offdiagonal xy per ordered Cartesian product",
        "entries": summaries,
        "scope": f"Separate six-permutation exterior replay of the {ROW_KEY} selected grade14 h4 row using archived physical free representatives, U_phys and right Morita pairing. Zero on the raw tensor weight basis covers every highest type768 N3 correction for this row. Other h4 rows and sN1 correction are separate.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         tuple(([PRODUCER] if producer is not None else []) + [WEDGE, physical.JOIN, split.JOIN])},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
