#!/usr/bin/env python3
"""Independent highest and all-mask cyclic audit of the primitive q1 source."""

import hashlib
import json
import struct
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-curvature-fourform-grade10-q1-theta12-00100-source-independent-audit-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def reverse(mask):
    return int(f"{mask:032b}"[::-1], 2)


def main():
    from generate_level18_direct_kernels import half_groups, highest, weight_basis
    from p06_psi_gamma_traceless_highest import source_step
    from p06_curvature_fourform_theta28_scalar_gate import sign

    producer_path = P06 / "actual-image-curvature-fourform-grade10-q1-theta12-00100-source.json"
    producer = json.loads(producer_path.read_text())
    assert producer["passed"] and producer["cyclic_phase"] == [-1]
    archive = ROOT / "data/eleven_dimensional_spinor_bridge/level12_00100_highest_weight_kernel.i16le"
    basis = weight_basis(12, highest("00100"), half_groups(0), half_groups(16))
    blob = archive.read_bytes()
    assert len(blob) == 2 * len(basis)
    values = struct.unpack("<" + "h" * len(basis), blob)
    source = {mask: value for mask, value in zip(basis, values) if value}
    assert len(basis) == producer["weight_space_columns"] == 181748
    assert len(source) == producer["source_support"] == 4004
    assert all(not source_step(source, root, True) for root in range(5))
    payload_path = ROOT / producer["payload"]
    packed = payload_path.read_bytes()
    assert packed[:8] == b"P06PSGH1" and sha(payload_path) == producer["payload_sha256"]
    n, = struct.unpack_from("<I", packed, 8)
    assert n == len(source) and len(packed) == 12 + 12 * n
    cyclic = dict(struct.unpack_from("<Iq", packed, 12 + 12 * i) for i in range(n))
    assert len(cyclic) == n and all(mask.bit_count() == 20 for mask in cyclic)
    rebuilt = {}
    for mask, value in cyclic.items():
        original = reverse(mask ^ 0xffffffff)
        factor = -1  # theta12 reversal parity even, archived cyclic phase negative
        for i in range(32):
            if original >> i & 1:
                factor *= sign(i)
        rebuilt[original] = factor * value
    assert rebuilt == source
    result = {
        "schema": "p06-grade10-q1-theta12-00100-source-independent-audit-v1",
        "passed": True,
        "highest_weight_columns": len(basis),
        "source_support": len(source),
        "all_cyclic_masks_equal": True,
        "formal_degree": 20,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (producer_path, archive, payload_path)},
        "scope": "Independent archived B5 highest seed, all five raising checks, and all-mask inverse cyclic equality for primitive q1 theta12 00100. Physical field normalization, C_sigma, Fhat, and selector open.",
    }
    assert not OUT.exists(), f"Refusing to overwrite {OUT}"
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), flush=True)


if __name__ == "__main__":
    main()
