#!/usr/bin/env python3
"""Source-only filtered h7 jets for ten valid candidate grade-eight channels."""

import hashlib
import json
import math
import struct
from pathlib import Path

import numpy as np

from p06_grade10_h12_full21_row0_2_dual_independent_v1 import formal_source, transform


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = BASE / "actual-image-curvature-fourform-grade8-full47-source-manifest-v1.json"
AUDIT = BASE / "actual-image-curvature-fourform-grade8-full47-source-manifest-independent-v1.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = BASE / "actual-image-curvature-fourform-grade8-h7-partial10-filtered-jets-v1.json"
INDICES = (2, 3, 4, 5, 22, 23, 24, 25, 37, 38)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def first_height(item):
    q = item["primitive_q"]
    theta = item["theta"] - 4 * item["s_power"]
    free = 32 - theta
    for radical in range(17):
        if not 0 <= free - radical <= 16:
            continue
        numerator = q - 1 + radical - free // 2
        if numerator >= 0 and numerator % 2 == 0:
            return radical
    raise AssertionError("no admissible first height")


def main():
    assert not OUT.exists()
    manifest = json.loads(MANIFEST.read_text())
    audit = json.loads(AUDIT.read_text())
    assert manifest["passed"] and audit["passed"]
    assert len(manifest["entries"]) == 47
    assert all(first_height(manifest["entries"][i]) == 7 and
               manifest["entries"][i]["formal_degree"] >= 7 for i in INDICES)
    blob = GAMMA.read_bytes()
    assert blob[:8] == b"SQPGATE1"
    gamma = np.frombuffer(blob, dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    inverse = np.eye(32, dtype=np.int64) - gamma[0] @ (gamma[1] + gamma[6])
    h = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    assert np.array_equal(h @ inverse, 2 * np.eye(32, dtype=np.int64))
    local = [(int(inverse[i, i]), int(inverse[i, 16 + i]),
              int(inverse[16 + i, i]), int(inverse[16 + i, 16 + i]))
             for i in range(16)]
    assert all(a * d - b * c == 2 for a, b, c, d in local)
    rows = []
    for index in INDICES:
        item = dict(manifest["entries"][index])
        item["theta_degree"] = item["theta"]
        assert sha(ROOT / item["payload"]) == item["payload_sha256"]
        formal = formal_source(item)
        assert formal and all(mask.bit_count() == item["formal_degree"] for mask in formal)
        numerator = transform(formal, local, 7)
        assert numerator and all((mask & 65535).bit_count() == 7 for mask in numerator)
        assert all(value % 2 == 0 for value in numerator.values())
        split = {mask: value // 2 for mask, value in numerator.items() if value}
        assert all(-(1 << 63) <= value < 1 << 63 for value in split.values())
        payload = BASE / f"actual-image-curvature-fourform-grade8-h7-source{index}-split-v1.bin"
        expected = (b"P06H8J07" + struct.pack("<I", len(split)) +
                    b"".join(struct.pack("<Iq", mask, value)
                             for mask, value in sorted(split.items())))
        if payload.exists():
            assert payload.read_bytes() == expected
        else:
            payload.write_bytes(expected)
        row = {
            "source_index": index,
            "q": item["q"],
            "primitive_q": item["primitive_q"],
            "theta": item["theta"],
            "s_power": item["s_power"],
            "irrep": item["irrep"],
            "copy": item["copy"],
            "formal_support": len(formal),
            "split_support": len(split),
            "split_gcd": math.gcd(*split.values()),
            "split_first_cell": list(min(split.items())),
            "payload": str(payload.relative_to(ROOT)),
            "payload_sha256": sha(payload),
            "source_payload_sha256": item["payload_sha256"],
        }
        rows.append(row)
        print(index, len(formal), len(split), flush=True)
    report = {
        "schema": "p06-grade8-h7-partial10-filtered-jets-v1",
        "passed": True,
        "first_height": 7,
        "source_indices": list(INDICES),
        "rows": rows,
        "normalization": "Cyclic source reconstructed and D5 lowered; inverse-H local-pair exterior rotor, radical N7, common A-prime /2",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (MANIFEST, AUDIT, GAMMA, Path(__file__))},
        "scope": "Source-only actual filtered split jets for ten h7-positive candidate channels. This is deliberately partial; the full 47-channel support census is separate. Full target, h6 ambient correction quotient, C_sigma compatibility and selector are not tested.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), flush=True)


if __name__ == "__main__":
    main()
