#!/usr/bin/env python3
"""Exact source and curvature rank on both transverse Spin10 trace-16 types."""

import hashlib
import json
import struct
from fractions import Fraction
from math import gcd, lcm
from pathlib import Path


root = Path(__file__).resolve().parents[2]
base = root / "docs/11d-offshell-work/P06"
run = base / "psi-gauge-active-q2-stream-v1"
names = ["q0-1", "q0-2", "q0-3", "q1-symmetric", "spinor", "q2-30001-1", "q2-30001-2"]


def load(name, opposite):
    prefix = "opposite-" if opposite else ""
    path = run / f"{prefix}{name}.bin"
    blob = path.read_bytes()
    assert blob[:8] == b"P06GAV1\0"
    assert struct.unpack_from("<I", blob, 8)[0] == 2400846
    offset = 16
    channels = []
    for _ in range(4):
        count = struct.unpack_from("<I", blob, offset)[0]
        offset += 4
        channel = dict(struct.unpack_from("<Iq", blob, offset + 12 * i) for i in range(count))
        assert len(channel) == count
        offset += 12 * count
        channels.append(channel)
    assert offset == len(blob)
    return channels


def primitive_kernel(rows):
    rows = [[Fraction(value) for value in row] for row in rows]
    pivots = []
    lead = 0
    for col in range(4):
        pivot = next((index for index in range(lead, len(rows)) if rows[index][col]), None)
        if pivot is None:
            continue
        rows[lead], rows[pivot] = rows[pivot], rows[lead]
        scale = rows[lead][col]
        rows[lead] = [value / scale for value in rows[lead]]
        for index in range(len(rows)):
            if index != lead and rows[index][col]:
                scale = rows[index][col]
                rows[index] = [a - scale * b for a, b in zip(rows[index], rows[lead])]
        pivots.append(col)
        lead += 1
        if lead == len(rows):
            break
    assert len(pivots) == 3
    free = next(col for col in range(4) if col not in pivots)
    vector = [Fraction(0)] * 4
    vector[free] = 1
    for row, col in enumerate(pivots):
        vector[col] = -rows[row][free]
    denominator = lcm(*(value.denominator for value in vector))
    integer = [int(value * denominator) for value in vector]
    content = gcd(*integer)
    integer = [value // content for value in integer]
    if integer[-1] < 0:
        integer = [-value for value in integer]
    return integer


results = {}
inputs = []
for opposite in (False, True):
    prefix = "opposite-" if opposite else ""
    data = [load(name, opposite) for name in names]
    receipt = json.loads((run / f"{prefix}seven-column-rank.json").read_text())
    inputs.append(run / f"{prefix}seven-column-rank.json")
    inputs += [run / f"{prefix}{name}.bin" for name in names]
    side = "16_minus" if opposite else "16_plus"
    # Tperp1=w5 Tperp0 whereas each q0/q2 gauge column is -w5 of its plus version.
    factors = [1, -10, -10, 0, 0, 1, 1] if opposite else [-1, 10, 10, 0, 0, -1, -1]
    inert_factor = -1 if opposite else 1
    side_results = {}
    for branch, source_channel in (("C_plus", 1), ("C_minus", 2)):
        active = receipt["branch_ranks"][branch]["integer_kernel_basis"]
        assert len(active) == 2 and all(len(column) == 7 for column in active)

        def candidate_row(channel, cell):
            source = [column[channel].get(cell, 0) for column in data]
            return [sum(active[index][j] * factors[j] * source[j] for j in range(7))
                    for index in range(2)] + [inert_factor * source[3], inert_factor * source[4]]

        basis = []
        pivots = []
        checked = 0
        for channel in (source_channel, 3):
            cells = sorted(set().union(*(column[channel] for column in data)))
            for cell in cells:
                original = candidate_row(channel, cell)
                row = [Fraction(value) for value in original]
                for pivot, normalized in basis:
                    scale = row[pivot]
                    if scale:
                        for col in range(pivot, 4):
                            row[col] -= scale * normalized[col]
                pivot = next((col for col, value in enumerate(row) if value), None)
                if pivot is not None:
                    scale = row[pivot]
                    basis.append((pivot, [value / scale for value in row]))
                    pivots.append({"channel": channel, "cell": cell, "values": original})
                checked += 1
        assert len(basis) == len(pivots) == 3
        kernel = primitive_kernel([pivot["values"] for pivot in pivots])
        verified = 0
        for channel in (source_channel, 3):
            cells = sorted(set().union(*(column[channel] for column in data)))
            for cell in cells:
                assert sum(a * b for a, b in zip(kernel, candidate_row(channel, cell))) == 0
                verified += 1
        assert verified == checked
        image = {}
        for cell in sorted(set().union(*(column[0] for column in data))):
            value = sum(a * b for a, b in zip(kernel, candidate_row(0, cell)))
            if value:
                image[cell] = value
        assert len(image) == 360
        side_results[branch] = {
            "source_rank": 3,
            "source_nullity": 1,
            "candidate_order": ["gauge_active_kernel_1", "gauge_active_kernel_2", "q1_alternating_00001", "q2_inert_00001"],
            "integer_kernel": kernel,
            "pivot_rows": pivots,
            "source_rows_checked": checked,
            "kernel_rows_verified": verified,
            "Fhat_image_nonzero": len(image),
            "Fhat_first_cell": next(iter(image)),
            "Fhat_first_value": next(iter(image.values())),
            "Fhat_max_abs": max(map(abs, image.values())),
        }
    results[side] = side_results

for branch in ("C_plus", "C_minus"):
    assert results["16_plus"][branch]["integer_kernel"] == results["16_minus"][branch]["integer_kernel"]

inputs += [
    base / "actual-image-psi-gauge-opposite-transport.json",
    base / "actual-image-psi-q2-theta21-30001-gauge-sources.json",
    root / "scripts/offshell11/p06_psi_q2_trace16_stream_rank.py",
]
report = {
    "schema": "p06-psi-q2-trace16-source-rank-v1",
    "passed": True,
    "trace_field_normalization": "Tperp0=T0-z e0; Tperp1=w5 Tperp0. Gauge-source ratios on 16+ are q0[-1,10,10], q2_30001[-1,-1]; on 16- they are the negatives. Inert L9/L10 source directions use plus scale1 and opposite scale-1.",
    "results": results,
    "input_sha256": {str(path.relative_to(root)): hashlib.sha256(path.read_bytes()).hexdigest() for path in inputs},
    "scope": "Exact necessary transverse trace16 source-membership and Fhat screen within the 2D gauge-active kernel plus q1 alternating and q2 inert spinor directions. Other irreps cannot carry trace16 by Spin10 branching. Full transverse144 source membership and off-shell closure remain.",
}
target = run / "trace16-source-rank.json"
target.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
print(hashlib.sha256(target.read_bytes()).hexdigest())
print({side: {branch: value["integer_kernel"] for branch, value in item.items()} for side, item in results.items()})
