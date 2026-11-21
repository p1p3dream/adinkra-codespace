#!/usr/bin/env python3
"""Exact 144 residual witness before new q2 inert source channels are added."""

import hashlib
import json
import struct
from fractions import Fraction
from pathlib import Path


root = Path(__file__).resolve().parents[2]
base = root / "docs/11d-offshell-work/P06"
gauge_dir = base / "psi-gauge-active-q2-stream-v1"
stream_dir = base / "psi-transverse-144-stream-v1"
gauge = json.loads((gauge_dir / "seven-column-rank.json").read_text())
trace = json.loads((gauge_dir / "trace16-source-rank.json").read_text())
names = ("q0-10001", "q2-30001-1", "q2-30001-2", "q1-01001-1", "q1-01001-2")


def load(chirality, name):
    blob = (stream_dir / f"{chirality}-{name}.bin").read_bytes()
    assert blob[:8] == b"P06GAV1\0" and struct.unpack_from("<I", blob, 8)[0] == 1555174
    offset = 16
    channels = []
    for _ in range(4):
        n = struct.unpack_from("<I", blob, offset)[0]
        offset += 4
        channels.append(dict(struct.unpack_from("<Iq", blob, offset + 12 * i) for i in range(n)))
        offset += 12 * n
    assert offset == len(blob)
    report = json.loads((stream_dir / f"{chirality}-{name}.json").read_text())
    assert report["passed"] and report["schema"] == "p06-psi-transverse-144-stream-v1"
    assert report["target_weight"] == [3, 1, 1, 1, 1 if chirality == "plus" else -1]
    assert [len(channel) for channel in channels] == [report["image_nonzero"], *report["membership_nonzero"]]
    return channels


def row_rank(rows):
    basis = []
    pivots = []
    for cell, original in rows:
        current = [Fraction(value) for value in original]
        for pivot, normalized in basis:
            factor = current[pivot]
            if factor:
                for col in range(pivot, len(current)):
                    current[col] -= factor * normalized[col]
        pivot = next((col for col, value in enumerate(current) if value), None)
        if pivot is not None:
            factor = current[pivot]
            basis.append((pivot, [value / factor for value in current]))
            pivots.append({"cell": cell, "values": original})
    return len(basis), pivots


results = {}
inputs = [
    gauge_dir / "seven-column-rank.json",
    gauge_dir / "trace16-source-rank.json",
    base / "actual-image-psi-q0-10001-144.json",
    base / "actual-image-psi-q2-theta21-30001-144-sources.json",
    base / "actual-image-psi-q1-theta19-01001-144plus-two-copy.json",
    base / "actual-image-psi-q1-theta19-01001-144minus-two-copy.json",
    root / "cuda/p06_psi_transverse_144_stream_v1.cu",
]
for chirality in ("plus", "minus"):
    data = [load(chirality, name) for name in names]
    inputs += [stream_dir / f"{chirality}-{name}.{suffix}" for name in names for suffix in ("bin", "json")]
    assert all(not column[channel] for column in data for channel in (1, 2))
    side = {}
    for branch in ("C_plus", "C_minus"):
        active = gauge["branch_ranks"][branch]["integer_kernel_basis"]
        trace_line = trace["results"]["16_plus"][branch]["integer_kernel"]
        coefficients = [sum(trace_line[k] * active[k][col] for k in range(2)) for col in range(7)]
        # Multiply physical sources by 18: q0 (11/2)->99,
        # q2 30001 (1/6)->3, q1 01001 (+2/9,-1/9)->(+4,-2).
        factors = [99 * coefficients[0], 3 * coefficients[5], 3 * coefficients[6],
                   4 if chirality == "plus" else -2, 4 if chirality == "plus" else -2]
        cells = sorted(set().union(*(column[3] for column in data)))
        rows = []
        for cell in cells:
            values = [sum(factors[index] * data[index][3].get(cell, 0) for index in range(3)),
                      factors[3] * data[3][3].get(cell, 0),
                      factors[4] * data[4][3].get(cell, 0)]
            rows.append((cell, values))
        rank, pivots = row_rank(rows)
        assert rank == 2
        assert pivots[0]["cell"] == (5363 if chirality == "plus" else 32142)
        two_column_minor = (pivots[0]["values"][0] * pivots[1]["values"][1]
                            - pivots[1]["values"][0] * pivots[0]["values"][1])
        assert two_column_minor
        # The two q1 copies have proportional N responses and span only one line.
        q1_first = data[3][3]
        q1_second = data[4][3]
        assert set(q1_first) == set(q1_second)
        assert all(q1_first[cell] == -4 * q1_second[cell] for cell in q1_first)
        image = {}
        for cell in sorted(set().union(*(column[0] for column in data))):
            value = sum(factors[index] * data[index][0].get(cell, 0) for index in range(3))
            if value:
                image[cell] = value
        assert len(image) == 8703
        side[branch] = {
            "N_old_rank_trace_survivor_plus_two_q1_01001": rank,
            "q1_01001_N_old_rank": 1,
            "N_old_cells_checked": len(cells),
            "pivot_rows": pivots,
            "trace_survivor_q1_copy1_minor": two_column_minor,
            "trace_survivor_Fhat_nonzero": len(image),
            "trace_survivor_Fhat_first_cell": next(iter(image)),
            "trace_survivor_Fhat_first_value_scaled18": next(iter(image.values())),
        }
    results[chirality] = side

report = {
    "schema": "p06-psi-q2-transverse-144-partial-rank-v1",
    "passed": True,
    "results": results,
    "field_source_common_scale": 18,
    "field_source_factors": {"q0_10001": 99, "q2_30001_each": 3,
                             "q1_01001_plus": 4, "q1_01001_minus": -2},
    "input_sha256": {str(path.relative_to(root)): hashlib.sha256(path.read_bytes()).hexdigest() for path in inputs},
    "scope": "Exact 144 highest necessary screen. The trace16-surviving source is not in C_sigma on 144. The two q1 01001 sources alone cannot cancel its N_old residual. The q2 inert 01001/11001 source channels remain open.",
}
target = stream_dir / "partial-144-rank.json"
target.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
print(hashlib.sha256(target.read_bytes()).hexdigest())
