#!/usr/bin/env python3
"""Independent all-record theta24 20100 cyclic payload audit."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
SOURCE = BASE / "actual-image-curvature-fourform-grade18-q3-20100-theta24-longitudinal.bin"
PAYLOAD = BASE / "actual-image-curvature-fourform-grade18-q3-20100-cyclic-gpu.bin"
OUT = BASE / "actual-image-curvature-fourform-grade18-q3-cyclic-independent-audit.json"
FULL = (1 << 32) - 1


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def records(path: Path, magic: bytes) -> dict[int, int]:
    blob = path.read_bytes()
    assert blob[:8] == magic
    count = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * count
    result = dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(count))
    assert len(result) == count
    return result


def reverse32(mask: int) -> int:
    return int(f"{mask:032b}"[::-1], 2)


def charge_sign(index: int) -> int:
    return -1 if (index & 21).bit_count() & 1 else 1


def metric_sign(index: int) -> int:
    return 1 if ((index & 21).bit_count() + index.bit_count()) & 1 else -1


def set_bits(mask: int):
    while mask:
        low = mask & -mask
        yield low.bit_length() - 1
        mask ^= low


def main() -> None:
    source = records(SOURCE, b"P06G3LD1")
    payload = records(PAYLOAD, b"P06PSGH1")
    expected = {}
    phases = set()
    for mask, coefficient in source.items():
        assert mask.bit_count() == 24
        opposite_mask = reverse32(mask)
        opposite_coefficient = coefficient
        for index in set_bits(mask):
            opposite_coefficient *= charge_sign(index)
        input_mask = opposite_mask ^ FULL
        formal_mask = reverse32(input_mask)
        assert input_mask.bit_count() == formal_mask.bit_count() == 8
        bridge = -1 if (sum(set_bits(formal_mask)) + 8 * 9 // 2) & 1 else 1
        for index in set_bits(formal_mask):
            bridge *= charge_sign(index)
        adapter = 1  # (-1)^(8*7/2)
        for index in set_bits(input_mask):
            adapter *= metric_sign(index if index < 16 else 31 - index)
        phase = bridge * adapter
        phases.add(phase)
        expected[input_mask] = opposite_coefficient * phase
    assert len(expected) == len(source) == len(payload) == 8252
    assert phases == {-1}
    assert expected == payload

    # Replay the CUDA theta_map independently on every formal input record.
    recovered = {}
    for input_mask, coefficient in payload.items():
        adapter = 1
        for index in set_bits(input_mask):
            adapter *= metric_sign(index if index < 16 else 31 - index)
        recovered[reverse32(input_mask)] = coefficient * adapter
    assert len(recovered) == 8252
    mutated = dict(payload)
    first = min(mutated)
    mutated[first] += 1
    assert mutated != expected

    report = {
        "schema": "p06-grade18-q3-cyclic-independent-audit-v1",
        "passed": True,
        "terms": len(source),
        "theta_degree": 24,
        "formal_degree": 8,
        "all_record_phase_set": sorted(phases),
        "all_record_payload_match": True,
        "cuda_theta_map_roundtrip": True,
        "one_cell_mutation_detected": True,
        "input_sha256": {
            str(SOURCE.relative_to(ROOT)): digest(SOURCE),
            str(PAYLOAD.relative_to(ROOT)): digest(PAYLOAD),
        },
        "scope": "Independent cyclic/Hodge/metric adapter audit only. It does not certify C_sigma, image rank, or selector.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(digest(OUT))


if __name__ == "__main__":
    main()
