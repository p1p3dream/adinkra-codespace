#!/usr/bin/env python3
"""Exact high-envelope L0 row for all three strict vector source channels."""

from __future__ import annotations

import hashlib
import json
from functools import lru_cache
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import vector_grade14_odd16_n2_probe as raw
import vector_grade14_strict_source_44_channel as source44
import vector_grade14_strict_source_m_row_exact as exact
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

OUT = ROOT / "results/direct_splitting_grade14_strict_source_high_row_20261031/receipt.json"


def project6(v):
    out = v
    for m in range(9):
        if m == 6:
            continue
        twice = exact.q2_apply(exact.q2_apply(out))
        for key, value in out.items():
            old = twice.get(key, (0, 0))
            twice[key] = old[0] - 4 * m * m * value[0], old[1] - 4 * m * m * value[1]
        out = {key: value for key, value in twice.items() if value != (0, 0)}
    check = exact.q2_apply(exact.q2_apply(out))
    for key, value in out.items():
        old = check.get(key, (0, 0))
        check[key] = old[0] - 144 * value[0], old[1] - 144 * value[1]
    if any(value != (0, 0) for value in check.values()):
        raise AssertionError("q6 exact eigencheck")
    return out


def act_channel(channel, offset, l, inverse_columns, dual_column=7):
    by_radical = []
    for vector in range(9):
        groups = {}
        for (gamma, mask), value in l[vector].items():
            groups.setdefault(gamma, []).append((mask, value))
        by_radical.append(groups)

    @lru_cache(maxsize=None)
    def active(physical, mask):
        out = {}
        for input_state, coefficient in inverse_columns[offset + physical].items():
            step, output = cd.active_word(mask, input_state)
            if step:
                old = out.get(output, (0, 0))
                out[output] = old[0] + step * coefficient[0], old[1] + step * coefficient[1]
        return tuple((key, value) for key, value in out.items() if value != (0, 0))

    @lru_cache(maxsize=None)
    def radical(gamma, a):
        return tuple(raw.radial_w2(gamma, a, dual_column).items())

    out = {}
    for vector, physical, a, coefficient in channel:
        for gamma, words in by_radical[vector].items():
            rv = radical(gamma, a)
            if not rv:
                continue
            for mask, lv in words:
                av = active(physical, mask)
                if not av:
                    continue
                pre = raw.zmul(coefficient, lv)
                for f, fa in av:
                    z = raw.zmul(pre, fa)
                    for r, factor in rv:
                        key = (f << 8) | r
                        old = out.get(key, (0, 0))
                        out[key] = old[0] + factor * z[0], old[1] + factor * z[1]
    return {key: value for key, value in out.items() if value != (0, 0)}


def main():
    for path, digest in ((cd.GAMMA, cd.GAMMA_SHA), (cd.SOURCE, cd.SOURCE_SHA),
                         (cd.SCREEN, cd.SCREEN_SHA), (cd.WEYL / "receipt.json", cd.WEYL_SHA),
                         (cd.WEYL_CODE, cd.WEYL_CODE_SHA), (cd.SERIES, cd.SERIES_SHA),
                         (cd.JOIN, cd.JOIN_SHA), (source44.REPS, source44.REPS_SHA)):
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise AssertionError(f"input drift {path}")
    t = cd.charge_dual()
    l = cd.read_l(t)
    channels = raw.source_channels(t) + [source44.channel(0, t)]
    _, inverse_columns = cd.read_join()
    projected = [project6(act_channel(channel, offset, l, inverse_columns))
                 for channel, offset in zip(channels, (44, 44, 0))]
    if any(len(x) != 64 for x in projected):
        raise AssertionError("high source support")
    a, b, c = projected
    for key in set(a) | set(c):
        x = a.get(key, (0, 0))
        y = c.get(key, (0, 0))
        if (5 * y[0] - 63 * x[0], 5 * y[1] - 63 * x[1]) != (0, 0):
            raise AssertionError("44 high output relation")
    anchors = ((1 << 8) | 110, (1 << 8) | 158)
    mat = [[a.get(k, (0, 0)), b.get(k, (0, 0))] for k in anchors]
    determinant = raw.zadd(raw.zmul(mat[0][0], mat[1][1]),
                           tuple(-x for x in raw.zmul(mat[0][1], mat[1][0])))
    if determinant == (0, 0):
        raise AssertionError("first two source channels not high rank two")
    result = {
        "schema": "direct-splitting-grade14-strict-source-high-row-exact-v1",
        "passed": True,
        "source_spinor": 0,
        "third_fock_column": 7,
        "common_L_denominator": 130,
        "q6_projector": "product_(m=0..8,m!=6)((2q)^2-4m^2)",
        "support": [len(x) for x in projected],
        "full_64_coordinate_relation": "5 P6 L0 X44=63 P6 L0 X4",
        "anchor_matrix": [[[int(z) for z in cell] for cell in row] for row in mat],
        "exact_gaussian_determinant": list(determinant),
        "boundary": "Exact one-column high-envelope transfer row. Full strict-source constraint kernel and intrinsic image still require M/N source residuals.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "support": [len(x) for x in projected],
                      "determinant_nonzero": determinant != (0, 0),
                      "receipt": str(OUT.relative_to(ROOT))}))


if __name__ == "__main__":
    main()
