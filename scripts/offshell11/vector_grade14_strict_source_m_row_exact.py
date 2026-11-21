#!/usr/bin/env python3
"""Exact Gaussian-integer q8 row for the three strict vector source channels."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import vector_grade14_odd16_n2_probe as raw
import vector_grade14_strict_source_44_channel as source44
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

OUT = ROOT / "results/direct_splitting_grade14_strict_source_m_row_20261031/receipt.json"


def source_component(columns, vector, dual_column, inverse_columns, offset):
    out = {}
    for v, physical, a, coefficient in columns:
        if v != vector:
            continue
        step, radical = cd.prime_act(a, dual_column)
        if not step:
            continue
        for fock, physical_coeff in inverse_columns[offset + physical].items():
            key = (fock << 8) | radical
            value = raw.zmul(coefficient, physical_coeff)
            value = step * value[0], step * value[1]
            out[key] = raw.zadd(out.get(key, (0, 0)), value)
    return {key: value for key, value in out.items() if value != (0, 0)}


def q2_apply(v):
    out = {}
    for key, value in v.items():
        f, r = key >> 8, key & 255
        for a in range(16):
            c = cd.radial_b(a, 15 - a)
            sf, nf = cd.prime_act(15 - a, f)
            sr, nr = cd.prime_act(a, r)
            target = (nf << 8) | nr
            scale = -c * sf * sr
            old = out.get(target, (0, 0))
            out[target] = old[0] + scale * value[0], old[1] + scale * value[1]
    return {key: value for key, value in out.items() if value != (0, 0)}


def project(v, target):
    out = v
    for m in range(9):
        if m == target:
            continue
        twice = q2_apply(q2_apply(out))
        for key, value in out.items():
            old = twice.get(key, (0, 0))
            twice[key] = old[0] - 4 * m * m * value[0], old[1] - 4 * m * m * value[1]
        out = {key: value for key, value in twice.items() if value != (0, 0)}
    check = q2_apply(q2_apply(out))
    for key, value in out.items():
        old = check.get(key, (0, 0))
        check[key] = old[0] - 4 * target * target * value[0], old[1] - 4 * target * target * value[1]
    if any(value != (0, 0) for value in check.values()):
        raise AssertionError("q exact eigencheck")
    return out


def project8(v):
    return project(v, 8)


def main():
    if hashlib.sha256(source44.REPS.read_bytes()).hexdigest() != source44.REPS_SHA:
        raise AssertionError("physical44 basis drift")
    t = cd.charge_dual()
    channels = raw.source_channels(t) + [source44.channel(0, t)]
    _, inverse_columns = cd.read_join()
    projected = []
    for channel, offset in zip(channels, (44, 44, 0)):
        source = source_component(channel, 0, 127, inverse_columns, offset)
        projected.append(project8(source))
    if any(len(x) != 128 for x in projected):
        raise AssertionError("extreme source support")
    base = projected[0]
    if projected[1] != base:
        raise AssertionError("gamma4/gamma2 q8 row mismatch")
    for key in base:
        x = base[key]
        y = projected[2].get(key, (0, 0))
        if (7 * y[0] + 33 * x[0], 7 * y[1] + 33 * x[1]) != (0, 0):
            raise AssertionError("44 q8 row ratio")
    anchor = min(base)
    result = {
        "schema": "direct-splitting-grade14-strict-source-q8-row-exact-v1",
        "passed": True,
        "source_spinor": 0,
        "vector_component": 0,
        "third_fock_column": 127,
        "q8_projector": "product_(m=0..7)((2q)^2-4m^2)",
        "support": [len(x) for x in projected],
        "full_128_coordinate_relation": "P8 X2=P8 X4; 7 P8 X44=-33 P8 X4",
        "first_anchor": [anchor >> 8, anchor & 255, *base[anchor]],
        "boundary": "Exact one-column q8 source row. Its extension to the full M_sigma residual uses Spin9 intertwiner multiplicity one and the saved extreme A/parity relation. N_old and full strict-source kernel remain separate.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "support": [len(x) for x in projected],
                      "receipt": str(OUT.relative_to(ROOT))}))


if __name__ == "__main__":
    main()
