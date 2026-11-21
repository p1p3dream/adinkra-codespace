#!/usr/bin/env python3
"""Exact four effective longitudinal120 columns for grade24 A330."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

from p06_curvature_fourform_longitudinal_sources import (
    ROOT, OUT, q0 as old_q0, q1 as old_q1, q2 as old_q2,
    z3, support, lefschetz, to_theta,
)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def divided_l(source: dict[int, int], divisor: int) -> dict[int, int]:
    state = lefschetz(source)
    assert all(value % divisor == 0 for value in state.values())
    return {mask: value // divisor for mask, value in state.items()}


sources = {
    "q0-theta24": divided_l(old_q0, 3),
    "q1-theta26": divided_l(old_q1, 2),
    "q2-theta28-00010": lefschetz(old_q2),
    "q3-theta30": support(z3),
}
assert [len(state) for state in sources.values()] == [728, 182, 28, 2]
assert [set(mask.bit_count() for mask in state) for state in sources.values()] == [{8}, {6}, {4}, {2}]
outputs = {}
for name, state in sources.items():
    payload = to_theta(state)
    path = OUT / f"actual-image-curvature-fourform-grade24-longitudinal-{name}.bin"
    path.write_bytes(b"P06PSGH1" + struct.pack("<I", len(payload)) +
                     b"".join(struct.pack("<Iq", mask, value) for mask, value in sorted(payload.items())))
    outputs[name] = {"path": str(path.relative_to(ROOT)), "sha256": sha(path),
                     "terms": len(payload), "max_abs": max(abs(value) for value in payload.values())}

receipt = {
    "schema": "p06-curvature-fourform-grade24-longitudinal-sources-v1",
    "passed": True,
    "input": "p=z, p²=1, A=z wedge v1 wedge v2 wedge v3, i_p A=v1 wedge v2 wedge v3",
    "channels": {
        "q0-theta24": "(L³/3!) wedge Z4(A)",
        "q1-theta26": "(L²/2!) wedge Z3(i_p A)",
        "q2-theta28-00010": "L wedge Z4(A), common value of p²A and p wedge i_p A",
        "q3-theta30": "Z3(i_p A), p²=1",
    },
    "transverse_kernel": "c_q2_base=(2/3)c_q0 and c_q2_10002=0; q2-second remains independent longitudinally",
    "outputs": outputs,
    "scope": "Exact source export only. Four effective longitudinal columns; the two q2 00010 maps coincide on this input. No source membership or full-family claim.",
}
path = OUT / "actual-image-curvature-fourform-grade24-longitudinal-sources.json"
path.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
print(sha(path))
