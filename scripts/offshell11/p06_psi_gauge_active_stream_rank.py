#!/usr/bin/env python3
"""Exact sparse-row rank certificate for the q<=2 gauge-active source family."""

import hashlib
import json
import struct
import sys
from fractions import Fraction
from math import gcd, lcm
from pathlib import Path


root = Path(__file__).resolve().parents[2]
run = root / "docs/11d-offshell-work/P06/psi-gauge-active-q2-stream-v1"
opposite = len(sys.argv) == 2 and sys.argv[1] == "--opposite"
assert len(sys.argv) == 1 or opposite
prefix = "opposite-" if opposite else ""
names = ["q0-1", "q0-2", "q0-3", "q1-symmetric", "spinor"]
if all((run / f"{prefix}q2-30001-{copy}.bin").exists() for copy in (1, 2)):
    names += ["q2-30001-1", "q2-30001-2"]


def read(name):
    blob = (run / f"{prefix}{name}.bin").read_bytes()
    assert blob[:8] == b"P06GAV1\0"
    cells, grade = struct.unpack_from("<II", blob, 8)
    assert cells == 2400846
    offset = 16
    channels = []
    for _ in range(4):
        n = struct.unpack_from("<I", blob, offset)[0]
        offset += 4
        channel = {}
        last = -1
        for _ in range(n):
            cell, value = struct.unpack_from("<Iq", blob, offset)
            offset += 12
            assert last < cell < cells and value
            channel[cell] = value
            last = cell
        channels.append(channel)
    assert offset == len(blob)
    report = json.loads((run / f"{prefix}{name}.json").read_text())
    assert report["passed"] and report["schema"] == "p06-psi-gauge-active-stream-v1"
    assert report["source_grade"] == grade and report["matrix_cells"] == cells
    if "target_weight" in report:
        assert report["target_weight"] == [1, 1, 1, 1, -1 if opposite else 1]
    assert [len(channel) for channel in channels] == [report["image_nonzero"], *report["membership_nonzero"]]
    return grade, channels


data = [read(name) for name in names]
assert [grade for grade, _ in data[:5]] == [17, 17, 17, 19, 21]
fhat_sign = 1
assert data[3][1][0] == {cell: fhat_sign * value for cell, value in data[4][1][0].items()}


def rank_rows(channels, column_count=None):
    if column_count is None:
        column_count = len(names)
    basis = []
    pivots = []
    ranks = []
    for channel in channels:
        cells = sorted(set().union(*(entry[1][channel] for entry in data)))
        for cell in cells:
            original = [entry[1][channel].get(cell, 0) for entry in data[:column_count]]
            row = [Fraction(value) for value in original]
            for pivot, normalized in basis:
                value = row[pivot]
                if value:
                    for col in range(pivot, len(row)):
                        row[col] -= value * normalized[col]
            pivot = next((col for col, value in enumerate(row) if value), None)
            if pivot is not None:
                scale = row[pivot]
                basis.append((pivot, [value / scale for value in row]))
                pivots.append({"channel": channel, "cell": cell, "values": original})
        ranks.append(len(basis))
    return ranks, pivots


def determinant(rows):
    n = len(rows)
    assert all(len(row) == n for row in rows)
    matrix = [[Fraction(value) for value in row] for row in rows]
    result = Fraction(1)
    for col in range(n):
        pivot = next((row for row in range(col, n) if matrix[row][col]), None)
        if pivot is None:
            return 0
        if pivot != col:
            matrix[pivot], matrix[col] = matrix[col], matrix[pivot]
            result = -result
        value = matrix[col][col]
        result *= value
        for row in range(col + 1, n):
            scale = matrix[row][col] / value
            for later in range(col, n):
                matrix[row][later] -= scale * matrix[col][later]
    assert result.denominator == 1
    return int(result)


def kernel_from_pivots(pivots):
    rows = [[Fraction(value) for value in pivot["values"]] for pivot in pivots]
    width = len(names)
    lead = 0
    pivot_columns = []
    for col in range(width):
        pivot = next((row for row in range(lead, len(rows)) if rows[row][col]), None)
        if pivot is None:
            continue
        rows[lead], rows[pivot] = rows[pivot], rows[lead]
        scale = rows[lead][col]
        rows[lead] = [value / scale for value in rows[lead]]
        for row in range(len(rows)):
            if row != lead and rows[row][col]:
                factor = rows[row][col]
                rows[row] = [a - factor * b for a, b in zip(rows[row], rows[lead])]
        pivot_columns.append(col)
        lead += 1
        if lead == len(rows):
            break
    assert lead == len(pivots)
    free_columns = [col for col in range(width) if col not in pivot_columns]
    basis = []
    for free in free_columns:
        vector = [Fraction(0)] * width
        vector[free] = 1
        for row, col in enumerate(pivot_columns):
            vector[col] = -rows[row][free]
        denominator = lcm(*(value.denominator for value in vector))
        integers = [int(value * denominator) for value in vector]
        content = gcd(*integers)
        integers = [value // content for value in integers]
        if integers[free] < 0:
            integers = [-value for value in integers]
        basis.append(integers)
    return basis


def verify_kernel(channels, basis):
    counts = [0] * len(basis)
    for channel in channels:
        cells = sorted(set().union(*(entry[1][channel] for entry in data)))
        for cell in cells:
            row = [entry[1][channel].get(cell, 0) for entry in data]
            for index, vector in enumerate(basis):
                assert sum(a * b for a, b in zip(row, vector)) == 0
                counts[index] += 1
    return counts


branches = {}
for branch, channels in (("C_plus", [0, 1, 3]), ("C_minus", [0, 2, 3])):
    first_five_ranks, first_five_pivots = rank_rows(channels, 5)
    assert first_five_ranks == [2, 3, 5]
    if not opposite:
        assert [(pivot["channel"], pivot["cell"]) for pivot in first_five_pivots] == [
            (0, 61987), (0, 820503), (channels[1], 782990), (3, 8511), (3, 10293)
        ]
    minor = determinant([pivot["values"] for pivot in first_five_pivots])
    if not opposite:
        assert minor == (-6131170772166290914047688704000000 if branch == "C_plus"
                         else -8997692172140141211524530176000000)
    else:
        assert minor
    ranks, pivots = rank_rows(channels)
    kernel = kernel_from_pivots(pivots)
    assert len(kernel) == len(names) - ranks[-1]
    checks = verify_kernel(channels, kernel)
    branches[branch] = {
        "channels": channels,
        "rank_by_prefix": ranks,
        "pivot_rows": pivots,
        "first_five_pivot_minor": minor,
        "nullity": len(names) - ranks[-1],
        "integer_kernel_basis": kernel,
        "kernel_row_checks": checks,
    }

report = {
    "schema": "p06-psi-gauge-active-stream-rank-v1",
    "columns": names,
    "channel_order": ["Fhat120", "M_plus", "M_minus", "N_old"],
    "branch_ranks": branches,
    "q1_symmetric_relative_to_q2_spinor_Fhat": fhat_sign,
    "q1_q2_equal_Fhat_nonzero_cells": len(data[3][1][0]),
    "stream_sha256": {
        f"{prefix}{name}.{suffix}": hashlib.sha256((run / f"{prefix}{name}.{suffix}").read_bytes()).hexdigest()
        for name in names for suffix in ("bin", "json")
    },
    "scope": ("Exact p=z gauge-highest row rank of the listed source columns. The opposite gauge chirality, full transverse source checks, and a complete q<=2 Hom conclusion remain."
              if len(names) == 7 else
              "Exact p=z gauge-highest row rank of five listed source columns. The two q2 30001 columns and opposite chirality remain."),
}
target = run / (prefix + ("seven-column-rank.json" if len(names) == 7 else "five-column-rank.json"))
target.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
print(hashlib.sha256(target.read_bytes()).hexdigest())
print("columns", names, "branch ranks", {key: value["rank_by_prefix"] for key, value in branches.items()})
