#!/usr/bin/env python3
"""Typed contragredient theta24 20100 to formal-degree-eight GPU payload."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

from p06_curvature_fourform_theta28_scalar_gate import sign
from p06_grade20_q3_20100_cyclic_payload import metric, reverse32, weight
from p06_psi_gamma_traceless_highest import source_step

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
SOURCE = BASE / "actual-image-curvature-fourform-grade18-q3-20100-theta24-longitudinal.bin"
SOURCE_RECEIPT = BASE / "actual-image-curvature-fourform-grade18-q3-20100-longitudinal.json"
FIELD = BASE / "actual-image-curvature-fourform-grade20-q3-20100-field-pairing-independent-audit.json"
OUT = BASE / "actual-image-curvature-fourform-grade18-q3-20100-cyclic-gpu.bin"
RECEIPT = BASE / "actual-image-curvature-fourform-grade18-q3-20100-cyclic-gpu.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    source_report = json.loads(SOURCE_RECEIPT.read_text())
    assert source_report["passed"] and source_report["payload_sha256"] == sha(SOURCE)
    blob = SOURCE.read_bytes()
    assert blob[:8] == b"P06G3LD1"
    count = struct.unpack_from("<I", blob, 8)[0]
    source = dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(count))
    assert len(source) == count and all(mask.bit_count() == 24 and weight(mask) == (2, 2, 2, 0, 0)
                                        for mask in source)
    opposite = {}
    longest_parity = 1  # (-1)^(24*23/2)
    for mask, value in source.items():
        target = reverse32(mask)
        factor = longest_parity
        for i in range(32):
            if mask >> i & 1:
                factor *= sign(i)
        assert target not in opposite
        opposite[target] = factor * value
    assert all(weight(mask) == (-2, -2, -2, 0, 0) for mask in opposite)
    assert all(not source_step(opposite, root, False) for root in range(4))

    payload = {}
    phases = set()
    for theta_mask, value in opposite.items():
        input_mask = theta_mask ^ 0xFFFFFFFF
        formal_mask = reverse32(input_mask)
        degree = formal_mask.bit_count()
        assert degree == 8 == input_mask.bit_count()
        bridge_sign = -1 if (sum(i for i in range(32) if formal_mask >> i & 1)
                             + degree * (degree + 1) // 2) & 1 else 1
        for i in range(32):
            if formal_mask >> i & 1:
                bridge_sign *= sign(i)
        adapter_sign = -1 if (degree * (degree - 1) // 2) & 1 else 1
        for i in range(32):
            if input_mask >> i & 1:
                adapter_sign *= metric(i if i < 16 else 31 - i)
        phase = bridge_sign * adapter_sign
        phases.add(phase)
        payload[input_mask] = value * phase
    assert len(payload) == count and len(phases) == 1
    # Exact inverse of CUDA theta_map, not a header-only relabeling.
    assert all((theta_mask ^ 0xFFFFFFFF) in payload for theta_mask in opposite)
    OUT.write_bytes(b"P06PSGH1" + struct.pack("<I", count) +
                    b"".join(struct.pack("<Iq", mask, value)
                             for mask, value in sorted(payload.items())))
    receipt = {
        "schema": "p06-grade18-q3-20100-cyclic-gpu-v1", "passed": True,
        "theta_degree": 24, "formal_degree": 8,
        "longest_weyl_parity": longest_parity, "phase_products": sorted(phases),
        "payload_terms": count, "payload_max_abs": max(map(abs, payload.values())),
        "payload": str(OUT.relative_to(ROOT)), "payload_sha256": sha(OUT),
        "source_sha256": sha(SOURCE),
        "scope": "Contragredient/C/top-cyclic typed degree-eight payload. Physical Hom scale is free; C_sigma and selector untested.",
    }
    RECEIPT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(RECEIPT))


if __name__ == "__main__":
    main()
