#!/usr/bin/env python3
"""Export both grade12 q1 theta14 00100 lines with exact cyclic typing."""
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
OUT = BASE / "actual-image-curvature-fourform-grade12-q1-theta14-00100-copies.json"
TARGET = highest("00100")


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def cyclic(source: dict[int, int]) -> tuple[dict[int, int], list[int]]:
    opposite = {}
    for mask, value in source.items():
        factor = -1  # (-1)^(14*13/2)
        for i in range(32):
            if mask >> i & 1:
                factor *= sign(i)
        opposite[reverse32(mask)] = factor * value
    assert all(weight(mask) == tuple(-x for x in TARGET) for mask in opposite)
    assert all(not source_step(opposite, root, False) for root in range(4))
    payload = {}
    phases = set()
    for mask, value in opposite.items():
        input_mask = mask ^ 0xffffffff
        formal_mask = reverse32(input_mask)
        degree = formal_mask.bit_count()
        assert degree == 18
        bridge = -1 if (sum(i for i in range(32) if formal_mask >> i & 1)
                        + degree * (degree + 1) // 2) & 1 else 1
        for i in range(32):
            if formal_mask >> i & 1:
                bridge *= sign(i)
        adapter = -1 if degree * (degree - 1) // 2 & 1 else 1
        for i in range(32):
            if input_mask >> i & 1:
                adapter *= metric(i if i < 16 else 31-i)
        phases.add(bridge * adapter)
        payload[input_mask] = value * bridge * adapter
    assert len(payload) == len(source) and len(phases) == 1
    return payload, sorted(phases)


def read_payload(path: Path) -> dict[int, int]:
    blob = path.read_bytes()
    assert blob[:8] == b"P06PSGH1"
    count = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * count
    return dict(struct.unpack_from("<Iq", blob, 12+12*i) for i in range(count))


def main() -> None:
    basis = weight_basis(14, TARGET, half_groups(0), half_groups(16))
    assert len(basis) == 348240
    entries = []
    payloads = []
    for copy in (1, 2):
        archive = ARCHIVE / f"level14_00100_highest_weight_kernel_{copy}.i16le"
        blob = archive.read_bytes()
        assert len(blob) == 2 * len(basis)
        coefficients = struct.unpack("<" + "h" * len(basis), blob)
        source = {mask: value for mask, value in zip(basis, coefficients) if value}
        assert source and all(not source_step(source, root, True) for root in range(5))
        payload, phases = cyclic(source)
        payloads.append(payload)
        path = BASE / f"actual-image-curvature-fourform-grade12-q1-theta14-00100-copy{copy}-longitudinal.bin"
        path.write_bytes(b"P06PSGH1" + struct.pack("<I", len(payload)) +
                         b"".join(struct.pack("<Iq", m, v) for m, v in sorted(payload.items())))
        entries.append({"copy": copy, "archive": str(archive.relative_to(ROOT)),
                        "archive_sha256": sha(archive), "source_support": len(source),
                        "payload_support": len(payload), "cyclic_phase": phases,
                        "formal_degree": 18, "payload": str(path.relative_to(ROOT)),
                        "payload_sha256": sha(path), "first_theta": list(min(source.items())),
                        "first_cuda": list(min(payload.items()))})
    geometric_path = BASE / "actual-image-curvature-fourform-grade12-q1-theta14-00100-longitudinal.bin"
    geometric = read_payload(geometric_path)
    comparisons = []
    for payload in payloads:
        first = next(iter(geometric))
        if set(geometric) == set(payload) and geometric[first] % payload[first] == 0:
            factor = geometric[first] // payload[first]
            comparisons.append(factor if geometric == {m: factor*v for m, v in payload.items()} else None)
        else:
            comparisons.append(None)
    assert sum(x is not None for x in comparisons) == 1
    geometric_copy = next(i+1 for i, x in enumerate(comparisons) if x is not None)
    other = 3 - geometric_copy
    witness = next((m, payloads[other-1][m]) for m in sorted(payloads[other-1])
                   if m not in payloads[geometric_copy-1])
    receipt = {"schema": "p06-grade12-q1-theta14-two-copy-v1", "passed": True,
               "source_weight_basis_columns": len(basis), "entries": entries,
               "geometric_copy": geometric_copy,
               "geometric_equals_factor_times_copy": comparisons[geometric_copy-1],
               "geometric_payload_sha256": sha(geometric_path),
               "independence_witness_cuda": list(witness),
               "scope": "Both archived theta14 00100 highest copies are exact formal-degree18 CUDA payloads. The nongeometric line is independent of the geometric calibration. Physical Hom scale, C_sigma, Fhat and null selector remain open."}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), geometric_copy, comparisons, [len(x) for x in payloads])


if __name__ == "__main__":
    main()
