#!/usr/bin/env python3
"""Read-only independent GPU cap-canary and sparse ABI audit."""

import hashlib
import json
import struct
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
RUN = P06 / "curvature-fourform-grade10-full38-stream-v1"
OUT = P06 / "actual-image-curvature-fourform-grade10-full38-gpu-preflight-independent-audit-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parse(path):
    blob = path.read_bytes()
    assert blob[:8] == b"P06GAV1\0"
    cells, degree = struct.unpack_from("<II", blob, 8)
    assert cells == 1639960 and degree == 14
    position = 16
    counts = []
    for _ in range(4):
        n, = struct.unpack_from("<I", blob, position)
        position += 4
        previous = -1
        for _ in range(n):
            cell, value = struct.unpack_from("<Iq", blob, position)
            position += 12
            assert cell > previous and cell < cells and value
            previous = cell
        counts.append(n)
    assert position == len(blob)
    return counts


def main():
    producer_path = P06 / "actual-image-curvature-fourform-grade10-full38-gpu-preflight-canaries.json"
    producer = json.loads(producer_path.read_text())
    assert producer["passed"]
    assert sha(producer_path) == "e5f6da9b574ccd449068f0d4040f49a4a485dc5bf31d39becf97eb7a46eeb4bd"
    for relative, digest in producer["input_sha256"].items():
        assert sha(ROOT / relative) == digest
    old = RUN / "low-old.bin"
    new = RUN / "low-new.bin"
    high = RUN / "high-cap-canary.bin"
    assert old.read_bytes() == new.read_bytes()
    assert sha(old) == sha(new) == producer["low_channel_stream_sha256"]
    assert sha(high) == producer["high_cap_stream_sha256"]
    low_old = json.loads((RUN / "low-old.json").read_text())
    low_new = json.loads((RUN / "low-new.json").read_text())
    high_report = json.loads((RUN / "high-cap-canary.json").read_text())
    assert low_old == low_new and all(x["passed"] for x in (low_old, high_report))
    assert all(x["matrix_cells"] == x["matrix_checks"] == 1639960 for x in
               (low_old, high_report))
    assert high_report["max_block"] == 222
    assert high_report["image_max_abs"] == producer["high_cap_image_max_abs"]
    assert high_report["raw_max_abs"] == producer["high_cap_raw_max_abs"]
    counts = {"low": parse(old), "high": parse(high)}
    assert all(sum(values) > 0 for values in counts.values())
    cuda_path = ROOT / "cuda/p06_curvature_fourform_longitudinal_membership_grade10_v1.cu"
    assert "#define PBW_MAX_SOURCE_ABS 20000000" in cuda_path.read_text()
    report = {
        "schema": "p06-grade10-full38-gpu-preflight-independent-audit-v1",
        "passed": True,
        "producer_sha256": sha(producer_path),
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (old, new, high, RUN / "low-old.json", RUN / "low-new.json",
                          RUN / "high-cap-canary.json", cuda_path)},
        "low_channel_byte_identical": True,
        "sparse_nonzero_counts": counts,
        "high_cap_image_max_abs": high_report["image_max_abs"],
        "high_cap_raw_max_abs": high_report["raw_max_abs"],
        "scope": "Read-only cap-only old/new byte equality and high-coefficient GPU canary with complete sparse binary ABI parse. Full38 four-mode output, C_sigma rank, and selector remain open.",
    }
    assert not OUT.exists(), f"Refusing to overwrite {OUT}"
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), flush=True)


if __name__ == "__main__":
    main()
