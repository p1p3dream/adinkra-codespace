#!/usr/bin/env python3
"""Exact contracted level-ten 00100 highest source from archived level twelve."""

import hashlib
import json
import math
import struct
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from generate_level18_direct_kernels import half_groups, highest, weight_basis
from p06_grade18_hook_highest_seeds import wedge_sign
from p06_psi_gamma_traceless_highest import source_step

ARCHIVE = ROOT / "data/eleven_dimensional_spinor_bridge/level12_00100_highest_weight_kernel.i16le"
P06 = ROOT / "docs/11d-offshell-work/P06"
PAYLOAD = P06 / "actual-image-curvature-fourform-grade8-theta10-00100-copy1-highest-contracted-v1.bin"
OUT = P06 / "actual-image-curvature-fourform-grade8-theta10-00100-highest-contraction-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    left, right = half_groups(0), half_groups(16)
    source_basis = weight_basis(12, highest("00100"), left, right)
    target_basis = weight_basis(10, highest("00100"), left, right)
    blob = ARCHIVE.read_bytes()
    assert len(blob) == 2*len(source_basis)
    source = {mask: value for mask, value in
              zip(source_basis, struct.unpack("<"+"h"*len(source_basis), blob)) if value}
    assert source and all(not source_step(source, r, True) for r in range(5))
    target = {}
    for mask in target_basis:
        value = 0
        for i in range(16):
            pair = (1 << i) | (1 << (31-i))
            if mask & pair:
                continue
            phase = -1 if (i & 21).bit_count() & 1 else 1
            value += phase*wedge_sign(pair, mask)*source.get(mask | pair, 0)
        if value:
            target[mask] = value
    assert target and all(not source_step(target, r, True) for r in range(5))
    divisor = math.gcd(*target.values())
    primitive = {mask: value//divisor for mask, value in target.items()}
    PAYLOAD.write_bytes(b"P06G08H1"+struct.pack("<I", len(primitive))+
                        b"".join(struct.pack("<Iq", mask, value)
                                 for mask, value in sorted(primitive.items())))
    receipt = {"schema": "p06-grade8-theta10-00100-highest-contraction-v1",
               "passed": True, "source_level": 12, "target_level": 10,
               "source_weight_basis": len(source_basis),
               "target_weight_basis": len(target_basis),
               "source_support": len(source), "target_support": len(primitive),
               "gcd_divisor": divisor,
               "highest_payload": str(PAYLOAD.relative_to(ROOT)),
               "highest_payload_sha256": sha(PAYLOAD),
               "highest_payload_bytes": PAYLOAD.stat().st_size,
               "input_sha256": {str(ARCHIVE.relative_to(ROOT)): sha(ARCHIVE)},
               "scope": "Exact Lefschetz-adjoint contraction produces a nonzero primitive θ10 00100 highest vector and all-five raising checks. No D5 longitudinal field pairing, cyclic export, C/Fhat or selector claim."}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True)+"\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
