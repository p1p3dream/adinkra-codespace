#!/usr/bin/env python3
"""Independent all-record theta26 20010 source and cyclic payload audit."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

from p06_psi_gamma_traceless_highest import WEIGHTS, source_step

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
SOURCE = BASE / "actual-image-curvature-fourform-grade18-q4-theta26-20010-longitudinal.bin"
PAYLOAD = BASE / "actual-image-curvature-fourform-grade18-q4-theta26-20010-cyclic-gpu.bin"
PROOF = BASE / "actual-image-curvature-fourform-grade18-q4-theta26-20010-longitudinal.json"
PRODUCER = BASE / "actual-image-curvature-fourform-grade18-q4-theta26-20010-cyclic-gpu.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path: Path, magic: bytes) -> dict[int, int]:
    blob = path.read_bytes()
    assert blob[:8] == magic
    count = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * count
    out = dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(count))
    assert len(out) == count
    return out


def reverse32(x: int) -> int:
    return int(f"{x:032b}"[::-1], 2)


def charge(i: int) -> int:
    return -1 if (i & 21).bit_count() & 1 else 1


def metric(i: int) -> int:
    return 1 if ((i & 21).bit_count() + i.bit_count()) & 1 else -1


def main() -> None:
    proof = json.loads(PROOF.read_text())
    producer = json.loads(PRODUCER.read_text())
    src = read(SOURCE, b"P06G18L1")
    gpu = read(PAYLOAD, b"P06PSGH1")
    assert len(src) == len(gpu) == 1118
    assert proof["payload_sha256"] == sha(SOURCE)
    assert producer["payload_sha256"] == sha(PAYLOAD)
    assert all(mask.bit_count() == 26 and
               tuple(sum(WEIGHTS[i][axis] for i in range(32) if mask >> i & 1)
                     for axis in range(5)) == (2, 2, 2, 0, 0) for mask in src)
    assert all(not source_step(src, root, True) for root in range(4))
    expected = {}
    phases = set()
    for mask, coefficient in src.items():
        dual = reverse32(mask)
        dual_value = -coefficient  # (-1)^(26*25/2)
        for i in range(32):
            if mask >> i & 1:
                dual_value *= charge(i)
        small = dual ^ 0xFFFFFFFF
        formal = reverse32(small)
        assert small.bit_count() == formal.bit_count() == 6
        bridge = -1 if (sum(i for i in range(32) if formal >> i & 1) + 21) & 1 else 1
        for i in range(32):
            if formal >> i & 1:
                bridge *= charge(i)
        cuda = -1  # (-1)^(6*5/2)
        for i in range(32):
            if small >> i & 1:
                cuda *= metric(i if i < 16 else 31 - i)
        phase = bridge * cuda
        phases.add(phase)
        expected[small] = dual_value * phase
    assert expected == gpu and phases == {-1}
    assert proof["regular_q4_typing_valid"] is True
    assert proof["regular_source_domain"] == "H^3(V) tensor Lambda^3(V); T(A)=U(p,i_p A)"
    assert proof["abstract_physical_coordinate"] == -168
    assert proof["abstract_opposite_invariant_pairing"] == "21"
    report = {
        "schema": "p06-grade18-q4-cyclic-independent-audit-v1", "passed": True,
        "source_sha256": sha(SOURCE), "payload_sha256": sha(PAYLOAD),
        "producer_sha256": sha(PRODUCER), "source_proof_sha256": sha(PROOF),
        "records_checked": len(src), "B5_to_D5_raising_checks": 4,
        "phase_products": sorted(phases),
        "scope": "Independent all-record cyclic replay and D5 highest check. Abstract physical Clebsch is bound to producer proof, not independently recomputed here. No C_sigma or selector claim.",
    }
    out = BASE / "actual-image-curvature-fourform-grade18-q4-cyclic-independent-audit.json"
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(out))


if __name__ == "__main__":
    main()
