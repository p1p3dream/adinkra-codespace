#!/usr/bin/env python3
"""Transport gauge-active source columns to the opposite Spin10 chirality."""

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path


root = Path(__file__).resolve().parents[2]
base = root / "docs/11d-offshell-work/P06"
columns = [
    ("q0-1", "actual-image-psi-q0-gauge-column1.bin", 0),
    ("q0-2", "actual-image-psi-q0-gauge-column2.bin", 0),
    ("q0-3", "actual-image-psi-q0-gauge-column3.bin", 0),
    ("q1-symmetric", "actual-image-psi-q1-theta19-gauge-highest.bin", 1),
    ("spinor", "actual-image-psi-q2-theta21-spinor-highest.bin", 2),
    ("q2-30001-1", "actual-image-psi-q2-theta21-30001-gauge-plus-copy1.bin", 2),
    ("q2-30001-2", "actual-image-psi-q2-theta21-30001-gauge-plus-copy2.bin", 2),
]


def load(path):
    blob = path.read_bytes()
    assert blob[:8] == b"P06PSGH1"
    count = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * count
    state = dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(count))
    assert len(state) == count
    return blob, state


def opposite(state, q):
    result = {}
    for mask, value in state.items():
        swapped = ((mask & 0x55555555) << 1) | ((mask & 0xAAAAAAAA) >> 1)
        paired = ((mask & 0x55555555) & ((mask & 0xAAAAAAAA) >> 1)).bit_count()
        odd = (mask & 0xAAAAAAAA).bit_count()
        sign = -1 if (odd + paired + ((q + 1) & 1)) & 1 else 1
        assert swapped not in result
        result[swapped] = sign * value
    return result


def serialize(state):
    output = bytearray(b"P06PSGH1" + struct.pack("<I", len(state)))
    for mask, value in sorted(state.items()):
        output.extend(struct.pack("<Iq", mask, value))
    return bytes(output)


reports = []
for name, filename, q in columns:
    source_blob, source = load(base / filename)
    target_blob = serialize(opposite(source, q))
    target = base / f"actual-image-psi-gauge-opposite-{name}.bin"
    target.write_bytes(target_blob)
    if name.startswith("q2-30001-"):
        copy = name[-1]
        archived = base / f"actual-image-psi-q2-theta21-30001-gauge-minus-copy{copy}.bin"
        assert target_blob == archived.read_bytes()
    reports.append({
        "column": name,
        "momentum_degree": q,
        "source_sha256": hashlib.sha256(source_blob).hexdigest(),
        "opposite_sha256": hashlib.sha256(target_blob).hexdigest(),
        "terms": len(source),
    })
report = {
    "schema": "p06-psi-gauge-active-opposite-transport-v1",
    "rule": "At p=z, the B5 Weyl element sends z to -z and e0 to e1; a q-momentum source on psi=z epsilon has q+1 powers of z, so S_minus=(-1)^(q+1) w5 S_plus.",
    "archived_30001_opposite_bytes_match": True,
    "columns": reports,
}
(base / "actual-image-psi-gauge-opposite-transport.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
print(json.dumps(report, sort_keys=True))
