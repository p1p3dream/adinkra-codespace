#!/usr/bin/env python3
"""Export both theta18 00100 target copies for the grade16 q1 longitudinal source."""
from __future__ import annotations

import hashlib
import json
import struct
import sys
from pathlib import Path

from p06_curvature_fourform_theta28_scalar_gate import sign
from p06_grade20_q3_20100_cyclic_payload import metric, reverse32, weight
from p06_psi_gamma_traceless_highest import source_step

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from generate_level18_direct_kernels import half_groups, highest, weight_basis

BASE = ROOT / "docs/11d-offshell-work/P06"
ARCHIVE = ROOT / "data/eleven_dimensional_spinor_bridge"
RECEIPT = BASE / "actual-image-curvature-fourform-grade16-q1-theta18-00100-copies.json"
TARGET = highest("00100")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source_to_cuda(source):
    theta_opposite = {}
    for mask, value in source.items():
        opposite = reverse32(mask)
        factor = -1  # (-1)^(18*17/2)
        for i in range(32):
            if mask >> i & 1:
                factor *= sign(i)
        theta_opposite[opposite] = factor * value
    assert all(weight(mask) == tuple(-x for x in TARGET) for mask in theta_opposite)
    assert all(not source_step(theta_opposite, root, False) for root in range(4))
    payload = {}
    phases = set()
    for theta_mask, value in theta_opposite.items():
        input_mask = theta_mask ^ 0xFFFFFFFF
        formal_mask = reverse32(input_mask)
        degree = formal_mask.bit_count()
        assert degree == 14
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
    assert len(payload) == len(source)
    assert len(phases) == 1
    return payload, sorted(phases)


def main():
    basis = weight_basis(18, TARGET, half_groups(0), half_groups(16))
    assert len(basis) == 348240
    entries = []
    vectors = []
    payload_vectors = []
    for copy in (1, 2):
        archive = ARCHIVE / f"level18_00100_highest_weight_kernel_{copy}.i16le"
        raw = archive.read_bytes()
        assert len(raw) == 2 * len(basis)
        coefficients = struct.unpack("<" + "h" * len(basis), raw)
        source = {mask: value for mask, value in zip(basis, coefficients) if value}
        assert source and all(not source_step(source, root, True) for root in range(5))
        vectors.append(source)
        payload, phases = source_to_cuda(source)
        payload_vectors.append(payload)
        path = BASE / f"actual-image-curvature-fourform-grade16-q1-theta18-00100-copy{copy}-longitudinal.bin"
        path.write_bytes(b"P06PSGH1" + struct.pack("<I", len(payload)) +
                         b"".join(struct.pack("<Iq", mask, value)
                                  for mask, value in sorted(payload.items())))
        entries.append({"copy": copy, "archive": str(archive.relative_to(ROOT)),
                        "archive_sha256": sha(archive), "source_support": len(source),
                        "payload_support": len(payload), "max_abs": max(map(abs, payload.values())),
                        "cyclic_phase": phases, "payload": str(path.relative_to(ROOT)),
                        "payload_sha256": sha(path)})
    assert vectors[0] != vectors[1]
    witness = next((mask, vectors[0].get(mask, 0), vectors[1].get(mask, 0))
                   for mask in sorted(set(vectors[0]) | set(vectors[1]))
                   if vectors[0].get(mask, 0) and not vectors[1].get(mask, 0))
    geometric_path = BASE / "actual-image-curvature-fourform-grade16-q1-theta18-00100-longitudinal.bin"
    geometric_blob = geometric_path.read_bytes()
    assert geometric_blob[:8] == b"P06PSGH1"
    geometric_count = struct.unpack_from("<I", geometric_blob, 8)[0]
    geometric = dict(struct.unpack_from("<Iq", geometric_blob, 12 + 12*i)
                     for i in range(geometric_count))
    assert geometric == {mask: 8*value for mask, value in payload_vectors[1].items()}
    assert any(mask not in payload_vectors[1] for mask in payload_vectors[0])
    report = {"schema": "p06-grade16-q1-theta18-00100-two-copy-cyclic-v1",
              "passed": True,
              "source_irrep": "00100",
              "source_weight": list(TARGET),
              "field_input": "p=z, A=z wedge v1 wedge v2 wedge v3, i_p A=v1 wedge v2 wedge v3",
              "source_weight_basis_columns": len(basis),
              "independence_witness": list(witness),
              "geometric_q1_equals_eight_times_copy2_on_all_masks": True,
              "geometric_payload_sha256": sha(geometric_path),
              "copy1_has_support_outside_geometric": True,
              "entries": entries,
              "scope": "Both exact theta18 00100 target copies are exported as formal-degree14 CUDA payloads. The existing geometric q1 payload is exactly eight times copy2 on every mask, so copy1 supplies the one missing independent q1 column. Physical Hom scale is free; C_sigma and selector are not claimed."}
    RECEIPT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(RECEIPT))


if __name__ == "__main__":
    main()
