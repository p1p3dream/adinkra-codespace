#!/usr/bin/env python3
"""Exact two-channel scalar overlap for the strict 330 four-form parent."""
import hashlib
import itertools
import json
import struct
import sys
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
import vector_grade14_strict_incoming_radical as old

OUT = ROOT / "results/direct_splitting_fourform330_scalar_20261031/receipt.json"
TRIPLES = list(itertools.combinations(range(9), 3))
PAIRS = list(itertools.combinations(range(9), 2))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def gaussian(value):
    re, im = int(round(value.real)), int(round(value.imag))
    if abs(value - complex(re, im)) > 1e-8:
        raise AssertionError("non-Gaussian coefficient")
    return re, im


def signed_form(indices):
    if len(set(indices)) != len(indices):
        return None
    sign = -1 if sum(indices[i] > indices[j] for i in range(len(indices))
                     for j in range(i + 1, len(indices))) & 1 else 1
    return tuple(sorted(indices)), sign


def frame():
    g = np.array(struct.unpack_from("<11264h", cd.GAMMA.read_bytes(), 72),
                 dtype=np.int64).reshape(11, 32, 32)
    c = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        c[a, 31 - a] = -1 if (a & 21).bit_count() & 1 else 1
    screen = json.loads(cd.SCREEN.read_text())["physical_to_canonical_screen"]
    h = [sum(complex(*phase) * g[int(axis)] for axis, phase in item.items())
         for item in screen]
    eye = np.eye(32, dtype=np.int64)
    for i in range(9):
        for j in range(9):
            want = 2 * eye if i == j else np.zeros((32, 32), dtype=np.int64)
            if not np.array_equal(h[i] @ h[j] + h[j] @ h[i], want):
                raise AssertionError("Euclidean Spin9 screen")
    return g, c, h


def operators(t, g, c, h):
    p, n = g[1], g[6]
    eye = np.eye(32, dtype=np.int64)
    result = []
    for i, j in PAIRS:
        b = c @ (2 * p @ n - eye) @ h[i] @ h[j]
        if not np.array_equal(b.T, -b):
            raise AssertionError("four-form C Gamma4 skewness")
        if np.count_nonzero(b[:16, :16]) or np.count_nonzero(b[16:, 16:]):
            raise AssertionError("four-form scalar polarization not one-radical")
        words = {}
        for r in range(16):
            for a in range(16, 32):
                value = gaussian(b[r, a])
                if value == (0, 0):
                    continue
                rr, sr = t[r]
                aa, sa = t[a]
                if not (rr < 16 <= aa):
                    raise AssertionError("charge dual half")
                key = rr, aa - 16
                words[key] = cd.zadd(words.get(key, (0, 0)), cd.zscale(value, sr * sa))
        result.append({k: v for k, v in words.items() if v != (0, 0)})
    return result


def radical_matrices(t, c, g, h, degree):
    metric = (c @ g[6])[:16, :16]
    combinations = PAIRS if degree == 2 else TRIPLES
    result = {}
    for indices in combinations:
        x = np.eye(32, dtype=np.int64)
        for i in indices:
            x = x @ h[i]
        matrix = metric @ x[:16, :16]
        if not np.array_equal(matrix.T, -matrix):
            raise AssertionError("radical form not skew")
        terms = []
        for a in range(16):
            for b in range(a + 1, 16):
                value = gaussian(matrix[a, b])
                if value == (0, 0):
                    continue
                aa, sa = t[a]
                bb, sb = t[b]
                sign = sa * sb
                if aa > bb:
                    aa, bb, sign = bb, aa, -sign
                terms.append((aa, bb, cd.zscale(value, sign)))
        result[indices] = terms
    return result


def physical44():
    result = []
    for i in range(8):
        result.append({(i, i): 1, (8, 8): -1})
    for i, j in PAIRS:
        result.append({(i, j): 1, (j, i): 1})
    assert len(result) == 44
    return result


def source_channel_a(radical):
    """44 symmetric tensor contracted with radical bivector into 36."""
    h_basis = physical44()
    result = []
    for r, s in PAIRS:
        terms = {}
        for physical, h in enumerate(h_basis):
            for (a, b), value in h.items():
                if a == r:
                    oriented = signed_form((s, b))
                    if oriented:
                        pair, sign = oriented
                        terms[(physical, pair)] = terms.get((physical, pair), 0) + value * sign
                if a == s:
                    oriented = signed_form((r, b))
                    if oriented:
                        pair, sign = oriented
                        terms[(physical, pair)] = terms.get((physical, pair), 0) - value * sign
        result.append(expand(terms, radical))
    return result


def source_channel_b(radical):
    """84 three-form contracted with radical three-form into 36."""
    result = []
    for r, s in PAIRS:
        terms = {}
        for physical, triple in enumerate(TRIPLES, start=44):
            for k, l in PAIRS:
                for external, other, factor in ((r, s, 1), (s, r, -1)):
                    form = signed_form((external, k, l))
                    if not form or form[0] != triple:
                        continue
                    target = signed_form((other, k, l))
                    if not target:
                        continue
                    key = physical, target[0]
                    terms[key] = terms.get(key, 0) + factor * form[1] * target[1]
        result.append(expand(terms, radical))
    return result


def expand(terms, radical):
    column = {}
    for (physical, form), factor in terms.items():
        if not factor:
            continue
        for a, b, coefficient in radical[form]:
            key = physical, a, b
            column[key] = cd.zadd(column.get(key, (0, 0)), cd.zscale(coefficient, factor))
    return [(physical, a, b, z) for (physical, a, b), z in sorted(column.items())
            if z != (0, 0)]


def coordinate(target, ops, source, rows, inverse):
    pa, pb, pc = target
    active_row, radical_row, radical_col = rows[pa], rows[pb], inverse[pc]

    @lru_cache(None)
    def active(generator, physical):
        total = (0, 0)
        for state, right in inverse[physical].items():
            step, out = cd.active_word(1 << generator, state)
            left = active_row.get(out)
            if step and left is not None:
                total = cd.zadd(total, cd.zscale(cd.zmul(left, right), step))
        return total

    @lru_cache(None)
    def radial(gamma, a, b):
        total = (0, 0)
        for state, right in radical_col.items():
            for out, step in cd.radial_w3(gamma, a, b, state).items():
                left = radical_row.get(out)
                if left is not None:
                    total = cd.zadd(total, cd.zscale(cd.zmul(left, right), step))
        return total

    total = (0, 0)
    for polarization in range(36):
        for physical, a, b, coefficient in source[polarization]:
            for (gamma, generator), operator in ops[polarization].items():
                if gamma in (a, b):
                    continue
                av = active(generator, physical)
                rv = radial(gamma, a, b)
                if av != (0, 0) and rv != (0, 0):
                    total = cd.zadd(total, cd.zmul(cd.zmul(cd.zmul(coefficient, operator), av), rv))
    return total


def main():
    for path, digest in ((cd.GAMMA, cd.GAMMA_SHA), (cd.SCREEN, cd.SCREEN_SHA),
                         (cd.JOIN, cd.JOIN_SHA), (cd.QN, cd.QN_SHA),
                         (cd.IMAGE, cd.IMAGE_SHA)):
        if sha(path) != digest:
            raise AssertionError(f"input drift {path}")
    t = cd.charge_dual()
    g, c, h = frame()
    ops = operators(t, g, c, h)
    rad36 = radical_matrices(t, c, g, h, 2)
    rad84 = radical_matrices(t, c, g, h, 3)
    a = source_channel_a(rad36)
    b = source_channel_b(rad84)
    rows, inverse = cd.read_join()
    values_a = [coordinate(target, ops, a, rows, inverse) for target in old.TARGETS]
    values_b = [coordinate(target, ops, b, rows, inverse) for target in old.TARGETS]
    b_values = [old.b_coordinate(target) for target in old.TARGETS]
    assert b_values == [48, -48, -48, 48]
    ratios = {}
    for label, values in (("44x36", values_a), ("84x84", values_b)):
        ratios[label] = [[v[0], v[1], denom] for v, denom in zip(values, b_values)]
    assert ratios["44x36"] == [[-1990656, 0, 48], [1990656, 0, -48],
                                [1990656, 0, -48], [-1990656, 0, 48]]
    assert ratios["84x84"] == [[1990656, 0, 48], [-1990656, 0, -48],
                                [-1990656, 0, -48], [1990656, 0, 48]]
    physical_ratios = {
        label: str(Fraction(values[0][0], values[0][2] * 192 * 192))
        for label, values in ratios.items()
    }
    assert physical_ratios == {"44x36": "-9/8", "84x84": "9/8"}
    mutated_a = [column[:] for column in a]
    mutated_a[0] = [(physical, x, y, (-z[0], -z[1]))
                    for physical, x, y, z in mutated_a[0]]
    mutated_values = [coordinate(target, ops, mutated_a, rows, inverse)
                      for target in old.TARGETS]
    mutated_ratios = [Fraction(v[0], denom) if v[1] == 0 else None
                      for v, denom in zip(mutated_values, b_values)]
    assert len(set(mutated_ratios)) > 1
    report = {
        "schema": "direct-splitting-fourform330-scalar-v1",
        "passed": True,
        "source_terms": {"44x36": [len(x) for x in a], "84x84": [len(x) for x in b]},
        "operator_terms": [len(x) for x in ops],
        "coordinate_targets": [list(x) for x in old.TARGETS],
        "b_coordinates": b_values,
        "raw_overlap_ratios": ratios,
        "physical_inverse_morita_denominator": 192 * 192,
        "normalized_scalar_units": physical_ratios,
        "one_polarization_sign_mutation_ratios": [str(value) for value in mutated_ratios],
        "mutation_detected": True,
        "bindings": {str(path.relative_to(ROOT)): sha(path) for path in (cd.GAMMA, cd.SCREEN, cd.JOIN, cd.QN, cd.IMAGE)},
        "boundary": "Two explicit K36,N2 source channels and four scalar coordinates only. These contractions do not classify all 330 sources or prove intrinsic scalar lattice equality unless exact proportionality and nonzero unit are separately established. No incoming odd16 or physical quotient claim.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT), "ratios": ratios}))


if __name__ == "__main__":
    main()
