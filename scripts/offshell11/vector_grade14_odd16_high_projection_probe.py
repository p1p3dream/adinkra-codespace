#!/usr/bin/env python3
"""Finite-field high-envelope projection of two bounded odd-16 source maps.

The q-polynomial acts on the complete first-two-Fock-factor vector, not on
the earlier raw N2 coordinate minor. A nonzero projected minor certifies
rank over characteristic zero. It does not compute the intrinsic image fiber.
"""

from __future__ import annotations

import hashlib
import json
import struct
import sys
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import vector_grade14_odd16_n2_probe as raw
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

OUT = ROOT / "results/direct_splitting_grade14_odd16_high_projection_20261031/receipt.json"
RAW_CODE_SHA = "f77ff0459757a63fea59d58eec502b1cda1f05678d20e93b5c99521b4c9b3eb9"


def add_scaled(out: dict[int, int], x: dict[int, int], scalar: int, prime: int) -> None:
    for key, value in x.items():
        new = (out.get(key, 0) + scalar * value) % prime
        if new:
            out[key] = new
        elif key in out:
            del out[key]


def run_prime(prime: int, radical_input: int, l, source, inverse_columns):
    if prime % 4 != 1:
        raise AssertionError("Gaussian phase requires split prime")
    ii = next(x for x in range(2, prime) if x * x % prime == prime - 1)

    def scalar(z):
        return (z[0] + ii * z[1]) % prime

    @lru_cache(maxsize=None)
    def active(triple: int, mask: int):
        result = {}
        for input_state, coefficient in inverse_columns[44 + triple].items():
            step, output = cd.active_word(mask, input_state)
            if step:
                result[output] = (result.get(output, 0) + step * scalar(coefficient)) % prime
        return tuple((i, v) for i, v in result.items() if v)

    @lru_cache(maxsize=None)
    def radial(gamma: int, a: int):
        return tuple(raw.radial_w2(gamma, a, radical_input).items())

    by_radical = []
    for vector in range(9):
        groups = {}
        for (gamma, mask), coefficient in l[vector].items():
            groups.setdefault(gamma, []).append((mask, scalar(coefficient)))
        by_radical.append(groups)

    outputs = []
    for channel in source:
        result = {}
        for vector, triple, a, coefficient in channel:
            cs = scalar(coefficient)
            for gamma, words in by_radical[vector].items():
                rvec = radial(gamma, a)
                if not rvec:
                    continue
                for mask, ls in words:
                    avec = active(triple, mask)
                    if not avec:
                        continue
                    base = cs * ls % prime
                    for i, va in avec:
                        for j, vr in rvec:
                            key = (i << 8) | j
                            value = (result.get(key, 0) + base * va * vr) % prime
                            if value:
                                result[key] = value
                            elif key in result:
                                del result[key]
        outputs.append(result)

    inv2 = pow(2, -1, prime)
    q_steps = []
    for i in range(256):
        row = []
        for j in range(256):
            paths = {}
            for a in range(16):
                ci = cd.radial_b(a, 15 - a)
                vi, oi = cd.prime_act(15 - a, i)
                vj, oj = cd.prime_act(a, j)
                key = (oi << 8) | oj
                value = (-inv2 * ci * vi * vj) % prime
                paths[key] = (paths.get(key, 0) + value) % prime
            row.append(tuple((k, v) for k, v in paths.items() if v))
        q_steps.append(row)

    def q_apply(v):
        out = {}
        for key, value in v.items():
            for target, factor in q_steps[key >> 8][key & 255]:
                new = (out.get(target, 0) + value * factor) % prime
                if new:
                    out[target] = new
                elif target in out:
                    del out[target]
        return out

    def high(v):
        out = v
        sizes = []
        for m in range(9):
            if m == 6:
                continue
            twice = q_apply(q_apply(out))
            add_scaled(twice, out, -m * m, prime)
            out = twice
            sizes.append(len(out))
        return out, sizes

    projected = [high(v) for v in outputs]
    a, b = (x[0] for x in projected)
    anchors = ((1 << 8) | 110, (1 << 8) | 158)
    for v in (a, b):
        q2v = q_apply(q_apply(v))
        add_scaled(q2v, v, -36, prime)
        if q2v:
            raise AssertionError("high projector fails q-squared-36 eigencheck")
    support = sorted(set(a) | set(b))
    first = next(((i, j, (a.get(i, 0) * b.get(j, 0) -
                           a.get(j, 0) * b.get(i, 0)) % prime)
                  for ni, i in enumerate(support) for j in support[ni + 1:]
                  if (a.get(i, 0) * b.get(j, 0) - a.get(j, 0) * b.get(i, 0)) % prime), None)
    return {
        "prime": prime,
        "sqrt_minus_one": ii,
        "radical_dual_column": radical_input,
        "raw_support": [len(v) for v in outputs],
        "high_projection_stage_support": [x[1] for x in projected],
        "projected_support": [len(a), len(b)],
        "anchor_projection_values": [[a.get(key, 0), b.get(key, 0)] for key in anchors],
        "nonzero_minor": None if first is None else [first[0] >> 8, first[0] & 255,
                                                      first[1] >> 8, first[1] & 255, first[2]],
        "projector_polynomial_unnormalized": "product_{m=0..8,m!=6}(q^2-m^2)",
    }


def main():
    if hashlib.sha256(Path(raw.__file__).read_bytes()).hexdigest() != RAW_CODE_SHA:
        raise AssertionError("raw evaluator drift")
    for path, digest in ((cd.GAMMA, cd.GAMMA_SHA), (cd.SOURCE, cd.SOURCE_SHA),
                         (cd.SCREEN, cd.SCREEN_SHA), (cd.WEYL / "receipt.json", cd.WEYL_SHA),
                         (cd.WEYL_CODE, cd.WEYL_CODE_SHA), (cd.SERIES, cd.SERIES_SHA),
                         (cd.JOIN, cd.JOIN_SHA)):
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise AssertionError(f"input drift {path}")
    weyl_receipt = json.loads((cd.WEYL / "receipt.json").read_text())
    transverse_records = 0
    for vector in (0, 2, 3, 4, 5, 7, 8, 9, 10):
        path = cd.WEYL / f"physical-vector-{vector:02d}.bin"
        blob = path.read_bytes()
        if hashlib.sha256(blob).hexdigest() != weyl_receipt["binary_payload_sha256_by_physical_vector"][str(vector)]:
            raise AssertionError("Weyl binary drift")
        if blob[:8] != b"V14WYL01":
            raise AssertionError("Weyl binary magic")
        version, index, count, denominator, max_degree = struct.unpack_from("<IIIII", blob, 8)
        if (version, index, denominator, max_degree) != (1, vector, 130, 7):
            raise AssertionError("Weyl binary header")
        for j in range(count):
            degree, mask, coefficient = struct.unpack_from("<BIq", blob, 28 + 13 * j)
            if degree > 7 or not coefficient or (mask & 0xFFFF).bit_count() % 2 != 1:
                raise AssertionError("transverse operator radical parity")
        transverse_records += count
    t = cd.charge_dual()
    l = cd.read_l(t)
    source = raw.source_channels(t)
    _, inverse_columns = cd.read_join()
    reports = [run_prime(p, 7, l, source, inverse_columns) for p in (65521, 65537)]
    zero_column_control = run_prime(65521, 0, l, source, inverse_columns)
    if zero_column_control["projected_support"] != [0, 0]:
        raise AssertionError("zero-column control drift")
    result = {
        "schema": "direct-splitting-grade14-odd16-high-projection-probe-v1",
        "passed": all(x["nonzero_minor"] is not None for x in reports),
        "reports": reports,
        "all_s_transverse_odd_radical_parity_records": transverse_records,
        "zero_column_control": zero_column_control,
        "boundary": "Modulo-prime q^2=36 high-envelope projection of two s0 transverse N1-to-N2 maps at dual Fock column7. Nonzero 2-by-2 minor proves characteristic-zero rank two; zero column0 is a control. No full DVR Smith or incoming-radical result.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": result["passed"], "receipt": str(OUT.relative_to(ROOT)),
                      "minor": [x["nonzero_minor"] for x in reports]}))
    if not result["passed"]:
        raise AssertionError("projected rank two failed")


if __name__ == "__main__":
    main()
