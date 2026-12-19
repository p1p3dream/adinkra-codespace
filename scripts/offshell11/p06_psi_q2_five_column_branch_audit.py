#!/usr/bin/env python3
"""Independent per-branch exact minor for the five available psi gauge columns."""

from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06/psi-gauge-active-q2-stream-v1"
OUT = BASE / "five-column-independent-branch-audit.json"
NAMES = ("q0-1", "q0-2", "q0-3", "q1-symmetric", "spinor")


def read(path):
    blob = path.read_bytes()
    if not blob.startswith(b"P06GAV1"):
        raise AssertionError("stream magic")
    cells, degree = struct.unpack_from("<II", blob, 8)
    at, channels = 16, []
    for _ in range(4):
        count = struct.unpack_from("<I", blob, at)[0]
        at += 4
        channel = dict(struct.unpack_from("<Iq", blob, at + 12 * i)
                       for i in range(count))
        at += 12 * count
        if len(channel) != count:
            raise AssertionError("duplicate sparse cell")
        channels.append(channel)
    if at != len(blob) or cells != 2_400_846:
        raise AssertionError("stream length or cell count")
    return degree, channels


def bareiss(matrix):
    a = [row[:] for row in matrix]
    n = len(a)
    sign, previous = 1, 1
    for k in range(n - 1):
        if not a[k][k]:
            j = next(j for j in range(k + 1, n) if a[j][k])
            a[k], a[j] = a[j], a[k]
            sign = -sign
        pivot = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                numerator = a[i][j] * pivot - a[i][k] * a[k][j]
                if numerator % previous:
                    raise AssertionError("Bareiss nonexact division")
                a[i][j] = numerator // previous
            a[i][k] = 0
        previous = pivot
    return sign * a[-1][-1]


def main():
    data = [read(BASE / f"{name}.bin") for name in NAMES]
    if [degree for degree, _ in data] != [17, 17, 17, 19, 21]:
        raise AssertionError("source degree ordering")
    channels = [entry[1] for entry in data]
    witnesses = {}
    for branch, index, expected in (
        ("plus", 1, -6131170772166290914047688704000000),
        ("minus", 2, -8997692172140141211524530176000000),
    ):
        rows = [(0, 61987), (0, 820503), (index, 782990),
                (3, 8511), (3, 10293)]
        matrix = [[column[channel].get(cell, 0) for column in channels]
                  for channel, cell in rows]
        determinant = bareiss(matrix)
        if determinant != expected:
            raise AssertionError(f"{branch} determinant drift")
        witnesses[branch] = {"rows": rows, "matrix": matrix,
                             "determinant": str(determinant), "rank": 5}
    report = {
        "schema": "p06-psi-q2-five-column-independent-branch-audit-v1",
        "passed": True,
        "columns": list(NAMES),
        "column_sha256": {name: hashlib.sha256((BASE / f"{name}.bin").read_bytes()).hexdigest()
                          for name in NAMES},
        "witnesses": witnesses,
        "scope": "Separate C_plus and C_minus gauge-highest necessary obstruction in five available columns. The two theta21 30001 columns are not included.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True,
                      "determinants": {k: v["determinant"] for k, v in witnesses.items()}}))


if __name__ == "__main__":
    main()
