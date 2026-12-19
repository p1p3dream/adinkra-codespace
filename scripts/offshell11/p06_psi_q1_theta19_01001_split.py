#!/usr/bin/env python3
"""Split two-copy theta19 01001 highest payloads into single-source GPU inputs."""

import hashlib
import json
import struct
from pathlib import Path


out = Path(__file__).resolve().parents[2] / "docs/11d-offshell-work/P06"
for chirality in ("plus", "minus"):
    source = out / f"actual-image-psi-q1-theta19-01001-144{chirality}-two-copy.bin"
    blob = source.read_bytes()
    assert blob[:8] == (b"P06P144+" if chirality == "plus" else b"P06P144-")
    assert struct.unpack_from("<I", blob, 8)[0] == 2
    offset = 12
    reports = []
    for copy in (1, 2):
        count = struct.unpack_from("<I", blob, offset)[0]
        offset += 4
        terms = blob[offset:offset + 12 * count]
        assert len(terms) == 12 * count
        offset += len(terms)
        payload = b"P06PSGH1" + struct.pack("<I", count) + terms
        target = out / f"actual-image-psi-q1-theta19-01001-144{chirality}-copy{copy}.bin"
        target.write_bytes(payload)
        reports.append({"copy": copy, "terms": count, "sha256": hashlib.sha256(payload).hexdigest()})
    assert offset == len(blob)
    report = {
        "schema": "p06-psi-q1-theta19-01001-144-split-v1",
        "chirality": chirality,
        "input_sha256": hashlib.sha256(blob).hexdigest(),
        "outputs": reports,
    }
    (out / f"actual-image-psi-q1-theta19-01001-144{chirality}-split.json").write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n"
    )
    print(json.dumps(report, sort_keys=True))
