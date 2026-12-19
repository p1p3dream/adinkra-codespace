#!/usr/bin/env python3
"""Independent exact rank audit of the grade-26 four-form source family."""

from __future__ import annotations

import hashlib
import json
import struct
from collections import Counter
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
RUN = BASE / "curvature-fourform-longitudinal-stream-v1"
NAMES = ("q0-theta26", "q1-theta28", "q2-theta30")


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(name: str) -> tuple[int, int, list[dict[int, int]]]:
    data = (RUN / f"{name}.bin").read_bytes()
    assert data[:8] == b"P06GAV1\0"
    cells, grade = struct.unpack_from("<II", data, 8)
    pos = 16
    channels = []
    for _ in range(4):
        length = struct.unpack_from("<I", data, pos)[0]
        pos += 4
        channel = {}
        for _ in range(length):
            cell, value = struct.unpack_from("<Iq", data, pos)
            pos += 12
            assert value and cell not in channel and cell < cells
            channel[cell] = value
        channels.append(channel)
    assert pos == len(data)
    return cells, grade, channels


def det3(rows: list[list[int]]) -> int:
    (a, b, c), (d, e, f), (g, h, i) = rows
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def main() -> None:
    hom_path = BASE / "actual-image-curvature-fourform-grade26-hom-independent.json"
    hom = json.loads(hom_path.read_text())
    assert [(x["theta_level"], x["channels"]) for x in hom["channels"]] == [
        (26, {"00010": 1}), (28, {"00100": 1}),
        (30, {"00010": 2}), (32, {}),
    ]
    source_path = BASE / "actual-image-curvature-fourform-longitudinal-sources.json"
    source = json.loads(source_path.read_text())
    assert source["B4Z4"] == -16 and source["B3Z3"] == 16
    assert source["field_input"] == "p=z, A=z wedge v1 wedge v2 wedge v3; i_p A=v1 wedge v2 wedge v3; p^2=1"
    data = [load(name) for name in NAMES]
    assert [x[:2] for x in data] == [(1639960, 6), (1639960, 4), (1639960, 2)]

    rows_plus = [[x[2][channel].get(cell, 0) for x in data]
                 for channel, cell in ((1, 740788), (3, 13884), (3, 16139))]
    rows_minus = [[x[2][channel].get(cell, 0) for x in data]
                  for channel, cell in ((2, 740788), (3, 13884), (3, 16139))]
    assert rows_plus == [
        [-2882880, 443520, -31680],
        [-16640, 66560, -16640],
        [416000, 133120, 16640],
    ]
    assert rows_minus == [[-x for x in rows_plus[0]], *rows_plus[1:]]
    assert det3(rows_plus) == -11578858536960000
    assert det3(rows_minus) == 11578858536960000

    pbw_path = ROOT / "results/primitive_scalar_pbw_v2/device.json.bin"
    pbw = pbw_path.read_bytes()
    assert pbw[:8] == b"OMEGAPB1"
    states = struct.unpack_from("<65536I", pbw, 64)

    def weight(mask: int) -> tuple[int, ...]:
        return tuple(sum(1 if ((a >> (4 - axis)) & 1) == 0 else -1
                         for a in range(16) if mask & (1 << a)) for axis in range(5))

    counts = Counter((x.bit_count(), weight(x)) for x in states)
    target = (2, 2, 2, 0, 0)
    shifts = {
        shift: sum(n * counts.get((degree + shift, tuple(w + t for w, t in zip(lam, target))), 0)
                   for (degree, lam), n in counts.items())
        for shift in range(-16, 17, 2)
    }
    assert {k: v for k, v in shifts.items() if v} == {2: 1639960}

    transverse_path = BASE / "actual-image-curvature-fourform-grade26-transverse-join.json"
    transverse = json.loads(transverse_path.read_text())
    assert transverse["passed"] and transverse["N_old_exact_relation"].startswith("N_old(q0)=11 N_old(q2)")
    assert transverse["constrained_transverse_combination"] == "q0 - 11 q2"

    seal_path = BASE / "actual-image-curvature-fourform-grade26-full-hom-no-go.json"
    seal = json.loads(seal_path.read_text())
    assert seal["passed"] and seal["four_mode_byte_identical"] and seal["sanitizer_errors"] == 0
    assert seal["C_plus_determinant"] == det3(rows_plus)
    assert seal["C_minus_determinant"] == det3(rows_minus)
    for relative, expected in seal["input_sha256"].items():
        assert digest(ROOT / relative) == expected

    inputs = [hom_path, source_path, transverse_path, pbw_path, seal_path]
    inputs += [RUN / f"{name}.bin" for name in NAMES]
    receipt = {
        "schema": "p06-curvature-fourform-grade26-full-hom-independent-audit-v1",
        "passed": True,
        "complete_hom_dimensions": [1, 1, 2, 0],
        "longitudinal_rows_plus": rows_plus,
        "longitudinal_rows_minus": rows_minus,
        "determinant_plus": det3(rows_plus),
        "determinant_minus": det3(rows_minus),
        "nonzero_degree_shift_cells": {"2": 1639960},
        "four_mode_seal_sha256": digest(seal_path),
        "inference": "The longitudinal120 restriction has rank three on q0, q1, and the common q2 longitudinal value. Its kernel is the q2-channel difference, whose transverse210 restriction is nonzero and fails N_old by the complete transverse join. Therefore the full four-channel grade26 source family has zero constrained-source kernel in either branch.",
        "scope": "Only unrestricted homogeneous grade26 polynomial A330 source maps. This is not a theorem about other grades, constrained A domains, compensators, or an off-shell curvature map.",
        "input_sha256": {str(path.relative_to(ROOT)): digest(path) for path in inputs},
    }
    output = BASE / "actual-image-curvature-fourform-grade26-full-hom-independent-audit.json"
    output.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(digest(output))


if __name__ == "__main__":
    main()
