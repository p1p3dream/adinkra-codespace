#!/usr/bin/env python3
"""Exact scalar-unit screen for strict 165-valued three-form parent."""

from __future__ import annotations

import hashlib
import itertools
import json
import struct
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
import vector_grade14_strict_incoming_radical as old_incoming

OUT = ROOT / "results/direct_splitting_form165_strict_scalar_20261031/receipt.json"
TARGETS = old_incoming.TARGETS


def operators(t, wrong_side=False):
    g = np.array(struct.unpack_from("<11264h", cd.GAMMA.read_bytes(), 72),
                 dtype=np.int64).reshape(11, 32, 32)
    p = g[1] + g[6]
    n = g[1] - g[6]
    charge = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        charge[a, 31 - a] = -1 if (a & 21).bit_count() & 1 else 1
    screen = json.loads(cd.SCREEN.read_text())["physical_to_canonical_screen"]
    result = []
    for polarization in screen:
        h = sum(complex(*phase) * g[int(axis)] for axis, phase in polarization.items())
        bilinear = (p @ n @ h @ charge) if wrong_side else (charge @ p @ n @ h)
        if not np.array_equal(bilinear.T, -bilinear):
            raise AssertionError("three-form gamma bilinear antisymmetry")
        if np.count_nonzero(bilinear[:16, :16]) or np.count_nonzero(bilinear[16:, 16:]):
            raise AssertionError("three-form scalar polarization not one-radical")
        words = {}
        for old_r in range(16):
            for old_a in range(16, 32):
                value = bilinear[old_r, old_a]
                if value == 0:
                    continue
                rr, sr = t[old_r]
                aa, sa = t[old_a]
                if not (rr < 16 <= aa):
                    raise AssertionError("charge-dual block transport")
                z = (int(round(value.real)), int(round(value.imag)))
                if complex(*z) != value:
                    raise AssertionError("nonintegral three-form coefficient")
                key = (rr, aa - 16)
                words[key] = cd.zadd(words.get(key, (0, 0)), cd.zscale(z, sr * sa))
        words = {key: value for key, value in words.items() if value != (0, 0)}
        if len(words) != 16:
            raise AssertionError("three-form one-radical operator support")
        result.append(words)
    return result


def sources(t):
    columns = json.loads(cd.SOURCE.read_text())["columns"]
    result = []
    for column in columns:
        out = []
        for triple, a, b, re, im in column:
            aa, sa = t[a]
            bb, sb = t[b]
            sign = sa * sb
            if aa > bb:
                aa, bb, sign = bb, aa, -sign
            out.append((triple, aa, bb, (sign * re, sign * im)))
        result.append(out)
    return result


def scalar_lie_covariance():
    g = np.array(struct.unpack_from("<11264h", cd.GAMMA.read_bytes(), 72),
                 dtype=np.int64).reshape(11, 32, 32)
    c = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        c[a, 31-a] = -1 if (a & 21).bit_count() & 1 else 1
    screen = json.loads(cd.SCREEN.read_text())["physical_to_canonical_screen"]
    h = [sum(complex(*phase) * g[int(axis)] for axis, phase in entry.items())
         for entry in screen]
    a = [c @ (g[1]+g[6]) @ (g[1]-g[6]) @ x for x in h]
    checks = 0
    for r, s in itertools.combinations(range(9), 2):
        k = -(h[r] @ h[s]).T
        for i in range(9):
            lhs = k @ a[i] + a[i] @ k.T
            rhs = -2*a[s] if i == r else 2*a[r] if i == s else np.zeros((32, 32), complex)
            if not np.array_equal(lhs, rhs):
                raise AssertionError(f"scalar-polarization Lie covariance {(r,s,i)}")
            checks += 1024
    return checks


def coordinate(target, l, source, rows, inverse):
    physical_a, physical_b, physical_c = target
    active_row, radical_row, radical_col = rows[physical_a], rows[physical_b], inverse[physical_c]

    @lru_cache(maxsize=None)
    def active(mask, triple):
        total = (0, 0)
        for state, right in inverse[44 + triple].items():
            step, output = cd.active_word(1 << mask, state)
            left = active_row.get(output)
            if step and left is not None:
                total = cd.zadd(total, cd.zscale(cd.zmul(left, right), step))
        return total

    @lru_cache(maxsize=None)
    def radial(gamma, a, b):
        total = (0, 0)
        for state, right in radical_col.items():
            for output, step in cd.radial_w3(gamma, a, b, state).items():
                left = radical_row.get(output)
                if left is not None:
                    total = cd.zadd(total, cd.zscale(cd.zmul(left, right), step))
        return total

    total = (0, 0)
    for vector in range(9):
        for triple, a, b, coefficient in source[vector]:
            for (gamma, active_mask), operator in l[vector].items():
                if gamma in (a, b):
                    continue
                av = active(active_mask, triple)
                rv = radial(gamma, a, b)
                if av != (0, 0) and rv != (0, 0):
                    total = cd.zadd(total, cd.zmul(cd.zmul(cd.zmul(coefficient, operator), av), rv))
    return total


def main():
    for path, digest in ((cd.GAMMA, cd.GAMMA_SHA), (cd.SOURCE, cd.SOURCE_SHA),
                         (cd.SCREEN, cd.SCREEN_SHA), (cd.JOIN, cd.JOIN_SHA),
                         (cd.QN, cd.QN_SHA), (cd.IMAGE, cd.IMAGE_SHA)):
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise AssertionError(f"input drift {path}")
    t = cd.charge_dual()
    lie_checks = scalar_lie_covariance()
    l = operators(t)
    x = sources(t)
    rows, inverse = cd.read_join()
    values = [coordinate(target, l, x, rows, inverse) for target in TARGETS]
    b_values = [old_incoming.b_coordinate(target) for target in TARGETS]
    if b_values != [48, -48, -48, 48]:
        raise AssertionError("scalar b comparison")
    ratios = [(value[0] // b if value[1] == 0 and value[0] % b == 0 else None)
              for value, b in zip(values, b_values)]
    scalar_proportional = len(set(ratios)) == 1 and ratios[0] is not None
    physical_ratio = Fraction(ratios[0], 192 * 192) if scalar_proportional else None
    if physical_ratio != Fraction(-3, 4):
        raise AssertionError("strict scalar physical normalization")
    wrong = operators(t, wrong_side=True)
    wrong_values = [coordinate(target, wrong, x, rows, inverse) for target in TARGETS]
    wrong_ratios = [Fraction(z[0], b) if z[1] == 0 else None
                    for z, b in zip(wrong_values, b_values)]
    if len(set(wrong_ratios)) == 1:
        raise AssertionError("wrong-side Gamma3 C mutation undetected")
    result = {
        "schema": "direct-splitting-strict-threeform165-scalar-first-gate-v1",
        "passed": scalar_proportional,
        "source": "C_i=(v1 wedge w1 wedge H_i) tensor X_i, with X_i in complete scalar-source K9 subset C_sigma",
        "operator": "A_i=(C Gamma_(v1+w1) Gamma_(v1-w1) Gamma_Hi)_rs W(D_r wedge D_s), charge-dual T before action",
        "operator_terms_by_screen": [len(item) for item in l],
        "full_dual_D_lie_entry_checks": lie_checks,
        "source_terms_by_screen": [len(item) for item in x],
        "physical_coordinate_targets": [list(target) for target in TARGETS],
        "coordinate_numerators": [list(value) for value in values],
        "b_coordinates": b_values,
        "ratios_numerator_to_b": ratios,
        "physical_inverse_morita_denominator": 192 * 192,
        "physical_leading_scalar_ratio_to_b": str(physical_ratio),
        "wrong_side_gamma3_c_ratios": [str(value) for value in wrong_ratios],
        "wrong_side_mutation_detected": True,
        "scalar_proportional": scalar_proportional,
        "boundary": "One explicit Spin9-singlet K9 source witness for the strict 165 parent. A zero does not exclude all scalar witnesses. A nonzero unit still requires incoming odd16, full Fhat normalization and intrinsic image checks; no off-shell claim.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": scalar_proportional, "ratios": ratios,
                      "receipt": str(OUT.relative_to(ROOT))}))


if __name__ == "__main__":
    main()
