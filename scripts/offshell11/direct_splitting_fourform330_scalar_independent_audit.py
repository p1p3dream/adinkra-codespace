#!/usr/bin/env python3
"""Separate exact two-channel 330 four-form scalar-coordinate replay."""
from __future__ import annotations

import hashlib
import itertools
import json
import struct
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import numpy as np

import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
PRIMARY = ROOT / "results/direct_splitting_fourform330_scalar_20261031/receipt.json"
OUT = ROOT / "results/direct_splitting_fourform330_scalar_20261031/independent_audit.json"
PAIRS = tuple(itertools.combinations(range(9), 2))
TRIPLES = tuple(itertools.combinations(range(9), 3))


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def zadd(x, y):
    return x[0] + y[0], x[1] + y[1]


def zmul(x, y):
    return x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def zscale(x, n):
    return x[0] * n, x[1] * n


def gaussian(x):
    out = round(x.real), round(x.imag)
    assert abs(x - complex(*out)) < 1e-8
    return out


def sign_sort(indices):
    if len(set(indices)) != len(indices):
        return None
    return tuple(sorted(indices)), (-1 if sum(indices[i] > indices[j]
                                          for i in range(len(indices))
                                          for j in range(i + 1, len(indices))) & 1 else 1)


def frame():
    gamma = np.array(struct.unpack_from("<11264h", cd.GAMMA.read_bytes(), 72),
                     dtype=np.int64).reshape(11, 32, 32)
    C = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        C[a, 31-a] = -1 if (a & 21).bit_count() & 1 else 1
    screen = json.loads(cd.SCREEN.read_text())["physical_to_canonical_screen"]
    h = [sum(complex(*phase) * gamma[int(axis)] for axis, phase in row.items())
         for row in screen]
    I = np.eye(32, dtype=np.int64)
    assert all(np.array_equal(h[i] @ h[j] + h[j] @ h[i],
                              2*I if i == j else np.zeros_like(I))
               for i in range(9) for j in range(9))
    return gamma, C, h


def tensors():
    metric44 = []
    for i in range(8):
        metric44.append({(i, i): 1, (8, 8): -1})
    for i, j in PAIRS:
        metric44.append({(i, j): 1, (j, i): 1})
    assert len(metric44) == 44
    return metric44


def source_columns(kind, radial):
    metric44 = tensors()
    out = []
    for r, s in PAIRS:
        coefficient = defaultdict(int)
        if kind == "44x36":
            for physical, h in enumerate(metric44):
                for (a, b), value in h.items():
                    for trigger, other, parity in ((r, s, 1), (s, r, -1)):
                        if a != trigger:
                            continue
                        oriented = sign_sort((other, b))
                        if oriented:
                            pair, sign = oriented
                            coefficient[(physical, pair)] += parity * sign * value
        else:
            assert kind == "84x84"
            for physical, triple in enumerate(TRIPLES, start=44):
                for k, l in PAIRS:
                    for external, other, parity in ((r, s, 1), (s, r, -1)):
                        oriented = sign_sort((external, k, l))
                        if not oriented or oriented[0] != triple:
                            continue
                        pair = sign_sort((other, k, l))
                        if pair:
                            coefficient[(physical, pair[0])] += parity * oriented[1] * pair[1]
        column = defaultdict(lambda: (0, 0))
        for (physical, form), factor in coefficient.items():
            if not factor:
                continue
            for a, b, z in radial[form]:
                key = physical, a, b
                column[key] = zadd(column[key], zscale(z, factor))
        out.append({key: z for key, z in column.items() if z != (0, 0)})
    return out


def build_words(gamma, C, h, dual):
    p, n = gamma[1], gamma[6]
    I = np.eye(32, dtype=np.int64)
    metric = (C @ n)[:16, :16]
    operators = []
    for i, j in PAIRS:
        B = C @ (2*p@n-I) @ h[i] @ h[j]
        assert np.array_equal(B.T, -B)
        assert not np.any(B[:16, :16]) and not np.any(B[16:, 16:])
        words = {}
        for old_r in range(16):
            for old_a in range(16, 32):
                value = gaussian(B[old_r, old_a])
                if value == (0, 0):
                    continue
                r, rs = dual[old_r]
                a, ass = dual[old_a]
                assert r < 16 <= a
                words[r, a-16] = zscale(value, rs*ass)
        assert len(words) == 16
        operators.append(words)
    radial = {}
    for degree, forms in ((2, PAIRS), (3, TRIPLES)):
        result = {}
        for form in forms:
            word = I
            for i in form:
                word = word @ h[i]
            B = metric @ word[:16, :16]
            assert np.array_equal(B.T, -B)
            terms = []
            for a in range(16):
                for b in range(a+1, 16):
                    z = gaussian(B[a, b])
                    if z == (0, 0):
                        continue
                    aa, sa = dual[a]
                    bb, sb = dual[b]
                    if aa > bb:
                        aa, bb, z = bb, aa, zscale(z, -1)
                    terms.append((aa, bb, zscale(z, sa*sb)))
            result[form] = terms
        radial[degree] = result
    return operators, radial


def coordinate(target, source, operators, rows, inverse):
    active_physical, radial_physical, radial_target = target
    @lru_cache(None)
    def active(generator, physical):
        acc = (0, 0)
        for input_state, right in inverse[physical].items():
            step, output_state = cd.active_word(1 << generator, input_state)
            left = rows[active_physical].get(output_state)
            if step and left is not None:
                acc = zadd(acc, zscale(zmul(left, right), step))
        return acc
    @lru_cache(None)
    def radical(gamma, a, b):
        acc = (0, 0)
        for input_state, right in inverse[radial_target].items():
            for output_state, step in cd.radial_w3(gamma, a, b, input_state).items():
                left = rows[radial_physical].get(output_state)
                if left is not None:
                    acc = zadd(acc, zscale(zmul(left, right), step))
        return acc
    total = (0, 0)
    for polarization, column in enumerate(source):
        for (physical, a, b), source_coefficient in column.items():
            for (gamma, generator), operator_coefficient in operators[polarization].items():
                if gamma == a or gamma == b:
                    continue
                left = active(generator, physical)
                right = radical(gamma, a, b)
                if left != (0, 0) and right != (0, 0):
                    total = zadd(total, zmul(zmul(zmul(source_coefficient,
                                                        operator_coefficient), left), right))
    return total


def main():
    primary = json.loads(PRIMARY.read_text())
    assert primary["passed"]
    dual = cd.charge_dual()
    gamma, C, h = frame()
    operators, radial = build_words(gamma, C, h, dual)
    source_a = source_columns("44x36", radial[2])
    source_b = source_columns("84x84", radial[3])
    assert [len(x) for x in source_a] == primary["source_terms"]["44x36"]
    assert [len(x) for x in source_b] == primary["source_terms"]["84x84"]
    rows, inverse = cd.read_join()
    targets = [tuple(x) for x in primary["coordinate_targets"]]
    result = {}
    for label, source in (("44x36", source_a), ("84x84", source_b)):
        values = [coordinate(target, source, operators, rows, inverse)
                  for target in targets]
        expect = [tuple(v[:2]) for v in primary["raw_overlap_ratios"][label]]
        assert values == expect
        ratios = [Fraction(value[0], b * 192 * 192)
                  for value, b in zip(values, primary["b_coordinates"])]
        assert len(set(ratios)) == 1
        assert str(ratios[0]) == primary["normalized_scalar_units"][label]
        result[label] = {"four_raw_coordinates": [list(x) for x in values],
                         "normalized_unit": str(ratios[0])}
    # Exact one-polarization sign mutation must break proportionality.
    mutated = [dict(column) for column in source_a]
    mutated[0] = {key: zscale(z, -1) for key, z in mutated[0].items()}
    changed = [coordinate(target, mutated, operators, rows, inverse)
               for target in targets]
    mutation_ratios = [str(Fraction(value[0], b))
                       for value, b in zip(changed, primary["b_coordinates"])]
    assert mutation_ratios == primary["one_polarization_sign_mutation_ratios"]
    assert len(set(mutation_ratios)) > 1
    receipt = {
        "schema": "direct-splitting-fourform330-scalar-independent-audit-v1",
        "passed": True,
        "primary_sha256": sha(PRIMARY),
        "charge_dual_operators_each": [len(x) for x in operators],
        "channel_results": result,
        "one_polarization_mutation_ratios": mutation_ratios,
        "scope": "Separate B/Z charge-dual source assembly and exact four-coordinate Morita contraction for two explicit K36,N2 channels. Raw ratios give normalized units -9/8 and +9/8 with 192² inverse-Morita denominator; sign mutation destroys proportionality. This is a finite scalar overlap, not all 330 sources, intrinsic scalar-lattice equality, or physical quotient.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (PRIMARY, cd.GAMMA, cd.SCREEN, cd.JOIN, cd.QN, cd.IMAGE)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), result)


if __name__ == "__main__":
    main()
