#!/usr/bin/env python3
"""First filtered split jet of the unique generic grade-eight h1 source."""

import hashlib
import json
import math
import struct
from pathlib import Path

import numpy as np

from p06_grade10_h12_full21_row0_2_dual_independent_v1 import formal_source, transform


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = P06 / "actual-image-curvature-fourform-grade8-full47-source-manifest-v1.json"
SOURCE_AUDIT = P06 / "actual-image-curvature-fourform-grade8-full47-source-manifest-independent-v1.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
PAYLOAD = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-split-v1.bin"
OUT = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-filtered-jet-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not PAYLOAD.exists() and not OUT.exists()
    manifest, audit = [json.loads(path.read_text()) for path in (MANIFEST, SOURCE_AUDIT)]
    assert manifest["passed"] and audit["passed"] and len(manifest["entries"]) == 47
    source = manifest["entries"][28]
    assert (source["q"], source["theta"], source["irrep"], source["copy"], source["s_power"],
            source["formal_degree"]) == (6, 20, "40010", 1, 0, 12)
    assert sha(ROOT / source["payload"]) == source["payload_sha256"]
    item = dict(source, theta_degree=20)
    formal = formal_source(item)
    assert formal and all(mask.bit_count() == 12 for mask in formal)
    blob = GAMMA.read_bytes()
    assert blob[:8] == b"SQPGATE1"
    gamma = np.frombuffer(blob, dtype="<i2", count=11*32*32, offset=72).astype(np.int64).reshape(11, 32, 32)
    h = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    inverse = np.eye(32, dtype=np.int64) - gamma[0] @ (gamma[1] + gamma[6])
    assert np.array_equal(h @ inverse, 2*np.eye(32, dtype=np.int64))
    local = [(int(inverse[i, i]), int(inverse[i, 16+i]),
              int(inverse[16+i, i]), int(inverse[16+i, 16+i])) for i in range(16)]
    assert all(a*d-b*c == 2 for a,b,c,d in local)
    numerator = transform(formal, local, 1)
    assert numerator and all(mask.bit_count() == 12 and (mask & 65535).bit_count() == 1
                             for mask in numerator)
    assert all(value % 2 == 0 for value in numerator.values())
    split = {mask: value//2 for mask,value in numerator.items() if value}
    assert split and all(-(1 << 63) <= value < (1 << 63) for value in split.values())
    with PAYLOAD.open("wb") as output:
        output.write(b"P06H8J01" + struct.pack("<I", len(split)))
        for mask,value in sorted(split.items()):
            output.write(struct.pack("<Iq", mask, value))
    report = {
        "schema": "p06-grade8-q6-theta20-40010-h1-filtered-jet-v1",
        "passed": True,
        "source_index": 28,
        "source_label": "primitive q6 theta20 40010 copy1",
        "first_generic_height": 1,
        "radical_degree": 1,
        "s_order": 0,
        "formal_degree": 12,
        "formal_support": len(formal),
        "split_support": len(split),
        "split_gcd": math.gcd(*split.values()),
        "split_first_cell": list(min(split.items())),
        "split_payload": str(PAYLOAD.relative_to(ROOT)),
        "split_sha256": sha(PAYLOAD),
        "normalization": "cyclic source to positive theta and D5 lower; formal to N1 split via inverse H exterior rotor; common A-prime /2",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (MANIFEST, SOURCE_AUDIT, GAMMA, ROOT/source["payload"])},
        "scope": "Exact one-source actual first filtered h1 split jet. Full Fhat target, h0 ambient correction quotient, C-sigma compatibility and selector survival are not tested.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(sha(OUT), len(formal), len(split), report["split_first_cell"], flush=True)


if __name__ == "__main__":
    main()
