#!/usr/bin/env python3
"""Small exact modular q-support screen for the stricter V tensor C_sigma parent.

This is only a necessary source-constraint screen. q=3 support does not
determine the B8=-5280 branch of N_old, and q=8 support does not determine
the sign-specific rank-one M_sigma constraint.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import vector_grade14_odd16_n2_probe as raw
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

OUT = ROOT / "results/direct_splitting_grade14_strict_source_q_20261031/receipt.json"
P = 65521
I = 24297
INV2 = pow(2, -1, P)


def scalar(z):
    return (z[0] + I * z[1]) % P


def q_apply(v):
    out = {}
    for key, value in v.items():
        f, r = key >> 8, key & 255
        for a in range(16):
            c = cd.radial_b(a, 15 - a)
            vf, nf = cd.prime_act(15 - a, f)
            vr, nr = cd.prime_act(a, r)
            target = (nf << 8) | nr
            w = (out.get(target, 0) - value * c * vf * vr * INV2) % P
            if w:
                out[target] = w
            elif target in out:
                del out[target]
    return out


def q_project(v, target):
    out = v
    for m in range(9):
        if m == target:
            continue
        twice = q_apply(q_apply(out))
        for key, value in out.items():
            w = (twice.get(key, 0) - m * m * value) % P
            if w:
                twice[key] = w
            elif key in twice:
                del twice[key]
        out = twice
    check = q_apply(q_apply(out))
    for key, value in out.items():
        w = (check.get(key, 0) - target * target * value) % P
        if w:
            check[key] = w
        elif key in check:
            del check[key]
    if check:
        raise AssertionError("q projection eigencheck")
    return out


def source_component(channel, vector, dual_column, inverse_columns):
    out = {}
    for v, triple, a, coefficient in channel:
        if v != vector:
            continue
        c = scalar(coefficient)
        step, radical = cd.prime_act(a, dual_column)
        if not step:
            continue
        for fock, physical in inverse_columns[44 + triple].items():
            if fock.bit_count() & 1:
                raise AssertionError("84 basis active parity")
            key = (fock << 8) | radical
            w = (out.get(key, 0) + c * step * scalar(physical)) % P
            if w:
                out[key] = w
            elif key in out:
                del out[key]
    return out


def main():
    for path, digest in ((cd.GAMMA, cd.GAMMA_SHA), (cd.SOURCE, cd.SOURCE_SHA),
                         (cd.SCREEN, cd.SCREEN_SHA), (cd.JOIN, cd.JOIN_SHA)):
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise AssertionError(f"input drift {path}")
    channels = raw.source_channels(cd.charge_dual())
    _, inverse_columns = cd.read_join()
    rows = []
    for channel_index, channel in enumerate(channels):
        for vector in range(9):
            for dual_column in (0, 7, 15, 31, 63, 127, 255):
                source = source_component(channel, vector, dual_column, inverse_columns)
                if not source:
                    continue
                p3 = q_project(source, 3)
                p8 = q_project(source, 8)
                rows.append({"channel": channel_index, "vector": vector,
                             "dual_column": dual_column, "source_support": len(source),
                             "q3_support": len(p3), "q8_support": len(p8)})
    receipt = {
        "schema": "direct-splitting-grade14-strict-source-q-screen-v1",
        "passed": bool(rows), "modulus": P, "sqrt_minus_one": I,
        "rows": rows,
        "boundary": "Partial third-column q-support screen only. Exact M_sigma and N_old source-kernel rank remains open; no vector-parent head conclusion.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "rows": len(rows),
                      "q3_nonzero": sum(bool(x["q3_support"]) for x in rows),
                      "q8_nonzero": sum(bool(x["q8_support"]) for x in rows),
                      "receipt": str(OUT.relative_to(ROOT))}))


if __name__ == "__main__":
    main()
