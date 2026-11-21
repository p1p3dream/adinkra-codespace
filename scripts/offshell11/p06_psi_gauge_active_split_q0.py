#!/usr/bin/env python3
"""Split the three sealed theta17 gauge-highest columns for exact row streaming."""

import hashlib
import json
import struct
from pathlib import Path


root = Path(__file__).resolve().parents[2]
base = root / "docs/11d-offshell-work/P06"
source = base / "actual-image-psi-three-copy-gauge-highest.bin"
blob = source.read_bytes()
assert blob[:8] == b"P06PS3H1"
assert struct.unpack_from("<I", blob, 8)[0] == 3
position = 12
outputs = []
for copy in (1, 2, 3):
    n = struct.unpack_from("<I", blob, position)[0]
    position += 4
    terms = blob[position:position + 12 * n]
    assert len(terms) == 12 * n
    position += len(terms)
    payload = b"P06PSGH1" + struct.pack("<I", n) + terms
    target = base / f"actual-image-psi-q0-gauge-column{copy}.bin"
    target.write_bytes(payload)
    outputs.append({"column": copy, "terms": n, "sha256": hashlib.sha256(payload).hexdigest()})
assert position == len(blob)
report = {
    "schema": "p06-psi-gauge-active-q0-split-v1",
    "source_sha256": hashlib.sha256(blob).hexdigest(),
    "outputs": outputs,
}
(base / "actual-image-psi-q0-gauge-split.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
print(json.dumps(report, sort_keys=True))
