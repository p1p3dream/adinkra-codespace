#!/usr/bin/env python3
"""Contragredient θ26 20100 to degree-six cyclic GPU payload."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

from p06_curvature_fourform_theta28_scalar_gate import sign
from p06_psi_gamma_traceless_highest import WEIGHTS, source_step


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
SOURCE = BASE / "actual-image-curvature-fourform-grade20-q3-20100-longitudinal.bin"
SOURCE_RECEIPT = BASE / "actual-image-curvature-fourform-grade20-q3-20100-longitudinal.json"
FIELD_RECEIPT = BASE / "actual-image-curvature-fourform-grade20-q3-20100-abstract-clebsch.json"
CONTROL = BASE / "actual-image-curvature-fourform-grade24-10002-source.json"
OUT = BASE / "actual-image-curvature-fourform-grade20-q3-20100-cyclic-gpu.bin"
RECEIPT = BASE / "actual-image-curvature-fourform-grade20-q3-20100-cyclic-gpu.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def reverse32(mask: int) -> int:
    return int(f"{mask:032b}"[::-1], 2)


def metric(a: int) -> int:
    return 1 if ((a & 21).bit_count() + a.bit_count()) & 1 else -1


def weight(mask: int) -> tuple[int, ...]:
    return tuple(sum(WEIGHTS[i][axis] for i in range(32) if mask >> i & 1) for axis in range(5))


def main() -> None:
    source_report = json.loads(SOURCE_RECEIPT.read_text())
    field = json.loads(FIELD_RECEIPT.read_text())
    control = json.loads(CONTROL.read_text())
    assert source_report["passed"] and field["passed"] and control["passed"]
    assert field["physical_projection_nonzero"] and field["physical_longitudinal_coefficient"] == 72
    assert control["cyclic_bridge_phase_products"] == [1]
    blob = SOURCE.read_bytes()
    assert blob[:8] == b"P06G3LD1" and sha(SOURCE) == source_report["payload_sha256"]
    count = struct.unpack_from("<I", blob, 8)[0]
    assert count == 1118 and len(blob) == 12 + 12 * count
    source = dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(count))
    assert len(source) == count and all(mask.bit_count() == 26 and weight(mask) == (2, 2, 2, 0, 0) for mask in source)

    # B5 longest Weyl C takes physical raised four-form source to its
    # contragredient line. Reversing 26 exterior labels is odd.
    opposite: dict[int, int] = {}
    for mask, value in source.items():
        target = reverse32(mask)
        factor = -1
        for i in range(32):
            if mask >> i & 1:
                factor *= sign(i)
        assert target not in opposite
        opposite[target] = factor * value
    assert len(opposite) == count
    assert all(weight(mask) == (-2, -2, -2, 0, 0) for mask in opposite)
    assert all(not source_step(opposite, root, False) for root in range(4))

    payload: dict[int, int] = {}
    phases = set()
    first = None
    for theta_mask, value in opposite.items():
        input_mask = theta_mask ^ 0xFFFFFFFF
        formal_mask = reverse32(input_mask)
        degree = formal_mask.bit_count()
        assert degree == 6 and input_mask.bit_count() == 6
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
        if first is None:
            first = [theta_mask, input_mask, formal_mask, value, phase, payload[input_mask]]
    assert len(payload) == count and phases == {-1}
    OUT.write_bytes(b"P06PSGH1" + struct.pack("<I", count) +
                    b"".join(struct.pack("<Iq", mask, value) for mask, value in sorted(payload.items())))
    report = {
        "schema": "p06-grade20-q3-20100-cyclic-gpu-v1",
        "passed": True,
        "theta_degree": 26,
        "formal_degree": 6,
        "physical_source_weight": [-2, -2, -2, 0, 0],
        "longest_weyl_transfer": "θ26 wedge reversal parity -1 times product of C charge signs; sends positive D5 120 highest to physical raised lowest",
        "cyclic_bridge": "formal mask=bit_reverse(complement(theta mask)); bridge phase times inverse CUDA theta_map phase",
        "cyclic_phase_products": sorted(phases),
        "first_coordinate": first,
        "payload_terms": count,
        "payload_max_abs": max(map(abs, payload.values())),
        "payload_sha256": sha(OUT),
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in (SOURCE, SOURCE_RECEIPT, FIELD_RECEIPT, CONTROL)},
        "scope": "Exact θ26 20100 contragredient cyclic payload for degree-six GPU membership. Free overall Hom scale; no C_sigma or Fhat result.",
    }
    RECEIPT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(RECEIPT))


if __name__ == "__main__":
    main()
