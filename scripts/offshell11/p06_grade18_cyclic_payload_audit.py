#!/usr/bin/env python3
"""Replay the CUDA theta-map ABI for every grade18 geometric payload."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

from p06_grade20_q1_longitudinal_source import metric, reverse32

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = BASE / "actual-image-curvature-fourform-grade18-regular-manifest.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def theta_to_formal(mask: int, value: int, degree: int) -> tuple[int, int]:
    phase = -1 if (degree * (degree - 1) // 2) & 1 else 1
    for a in range(32):
        if mask & (1 << a):
            phase *= metric(a if a < 16 else 31 - a)
    return reverse32(mask), phase * value


def main() -> None:
    manifest = json.loads(MANIFEST.read_text())
    assert manifest["passed"] and not manifest["complete_g18"]
    outputs = []
    for entry in manifest["available_geometric_columns"]:
        path = ROOT / entry["payload"]
        blob = path.read_bytes()
        assert sha(path) == entry["payload_sha256"] and blob[:8] == b"P06PSGH1"
        count = struct.unpack_from("<I", blob, 8)[0]
        assert count == entry["terms"] and len(blob) == 12 + 12 * count
        degree = entry["formal_degree"]
        theta = [struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(count)]
        assert all(mask.bit_count() == degree and value for mask, value in theta)
        assert theta == sorted(theta)
        formal = [theta_to_formal(mask, value, degree) for mask, value in theta]
        assert len({mask for mask, _ in formal}) == count
        assert min(formal) == tuple(entry["formal_first"])
        assert min(theta) == tuple(entry["theta_first"])
        assert max(abs(value) for _, value in formal) == entry["max_abs"]
        outputs.append({"name": entry["name"], "payload_sha256": sha(path),
                        "count": count, "formal_grade": degree,
                        "first_formal": list(min(formal)),
                        "first_theta": list(min(theta))})
    receipt = {
        "schema": "p06-grade18-cyclic-payload-audit-v1", "passed": True,
        "manifest_sha256": sha(MANIFEST), "payloads": outputs,
        "cuda_phase": "(-1)^(d(d-1)/2) times product metric(a if a<16 else 31-a), then bitreverse32",
        "scope": "All six P06PSGH1 payloads roundtrip through the exact CUDA theta_map ABI. This does not certify the two missing hook columns or any C_sigma rank.",
    }
    out = BASE / "actual-image-curvature-fourform-grade18-cyclic-payload-audit.json"
    out.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(out))


if __name__ == "__main__":
    main()
