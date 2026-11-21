#!/usr/bin/env python3
"""Form the exact 144 highest combination indicated by a first N residual ratio."""

import hashlib
import json
import struct
from pathlib import Path

out = Path(__file__).resolve().parents[2] / "docs/11d-offshell-work/P06"
for chirality in ("plus", "minus"):
    columns = []
    source_hashes = []
    for copy in (1, 2):
        blob = (out / f"actual-image-psi-q1-theta19-01001-144{chirality}-copy{copy}.bin").read_bytes()
        assert blob[:8] == b"P06PSGH1"
        count = struct.unpack_from("<I", blob, 8)[0]
        assert len(blob) == 12 + count * 12
        terms = dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(count))
        assert len(terms) == count
        columns.append(terms)
        source_hashes.append(hashlib.sha256(blob).hexdigest())
    for factor in (4, 5):
        combined = columns[0].copy()
        for mask, value in columns[1].items():
            combined[mask] = combined.get(mask, 0) + factor * value
        combined = {mask: value for mask, value in combined.items() if value}
        payload = bytearray(b"P06PSGH1" + struct.pack("<I", len(combined)))
        for mask, value in sorted(combined.items()):
            assert -(1 << 63) <= value < (1 << 63)
            payload.extend(struct.pack("<Iq", mask, value))
        target = out / f"actual-image-psi-q1-theta19-01001-144{chirality}-copy1-plus{factor}copy2.bin"
        target.write_bytes(payload)
        report = {
            "schema": "p06-psi-q1-theta19-01001-combination-v1",
            "chirality": chirality,
            "coefficients": [1, factor],
            "input_sha256": source_hashes,
            "terms": len(combined),
            "payload_sha256": hashlib.sha256(payload).hexdigest(),
        }
        target.with_suffix(".json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
        print(json.dumps(report, sort_keys=True))
