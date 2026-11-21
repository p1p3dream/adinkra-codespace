#!/usr/bin/env python3
"""Independent all-mask archive and cyclic audit for grade12 q1/q2 copies."""
from __future__ import annotations

import hashlib
import json
import math
import struct
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "scripts/offshell11"))
from generate_level18_direct_kernels import half_groups, highest, weight_basis
from p06_psi_gamma_traceless_highest import source_step

BASE = ROOT / "docs/11d-offshell-work/P06"
ARCH = ROOT / "data/eleven_dimensional_spinor_bridge"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def archive_state(level: int, label: str, copy: int, basis: list[int]) -> dict[int, int]:
    path = ARCH / f"level{level}_{label}_highest_weight_kernel_{copy}.i16le"
    data = path.read_bytes()
    assert len(data) == 2 * len(basis)
    values = struct.unpack("<" + "h" * len(basis), data)
    return {m: v for m, v in zip(basis, values) if v}


def phase(mask: int, degree: int) -> int:
    rev = int(f"{mask:032b}"[::-1], 2)
    # Longest Weyl on theta, cyclic complement, bridge and inverse CUDA adapter.
    sgn = lambda i: -1 if (i & 21).bit_count() & 1 else 1
    met = lambda i: 1 if (((i & 21).bit_count() + i.bit_count()) & 1) else -1
    weyl = (-1) ** (degree * (degree - 1) // 2)
    for i in range(32):
        if mask >> i & 1:
            weyl *= sgn(i)
    inp = rev ^ 0xffffffff
    formal = int(f"{inp:032b}"[::-1], 2)
    d = 32 - degree
    assert formal.bit_count() == d
    bridge = (-1) ** (sum(i for i in range(32) if formal >> i & 1) + d * (d + 1) // 2)
    for i in range(32):
        if formal >> i & 1:
            bridge *= sgn(i)
        if inp >> i & 1:
            bridge *= met(i if i < 16 else 31 - i)
    bridge *= (-1) ** (d * (d - 1) // 2)
    return weyl * bridge


def transport(source: dict[int, int], degree: int) -> tuple[dict[int, int], list[int]]:
    out = {}
    phases = set()
    for mask, value in source.items():
        input_mask = (int(f"{mask:032b}"[::-1], 2)) ^ 0xffffffff
        p = phase(mask, degree)
        phases.add(p)
        out[input_mask] = p * value
    assert len(out) == len(source)
    return out, sorted(phases)


def read_payload(path: Path) -> dict[int, int]:
    blob = path.read_bytes()
    assert blob[:8] == b"P06PSGH1"
    n = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * n
    pairs = [struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(n)]
    assert len(dict(pairs)) == n
    return dict(pairs)


def main() -> None:
    checks = []
    for q, degree, label in [(1, 14, "00100"), (2, 16, "00010")]:
        primary = BASE / f"actual-image-curvature-fourform-grade12-q{q}-theta{degree}-{label}-copies.json"
        receipt = json.loads(primary.read_text())
        basis = weight_basis(degree, highest(label), half_groups(0), half_groups(16))
        assert len(basis) == receipt["source_weight_basis_columns"] == 348240
        geometric = read_payload(BASE / f"actual-image-curvature-fourform-grade12-q{q}-theta{degree}-{label}-longitudinal.bin")
        sources = []
        for copy in (1, 2):
            seed = archive_state(degree, label, copy, basis)
            assert not any(source_step(seed, r, True) for r in range(5))
            if q == 2:
                state = source_step(source_step(seed, 3, False), 4, False)
                assert state and not any(source_step(state, r, True) for r in range(4))
                divisor = math.gcd(*state.values())
                state = {m: v // divisor for m, v in state.items()}
            else:
                divisor = 1
                state = seed
            source, phases = transport(state, degree)
            path = BASE / f"actual-image-curvature-fourform-grade12-q{q}-theta{degree}-{label}-copy{copy}-longitudinal.bin"
            assert source == read_payload(path)
            assert sha(path) == receipt["entries"][copy - 1]["payload_sha256"]
            assert phases == receipt["entries"][copy - 1]["cyclic_phase"] == [-1]
            assert divisor == receipt["entries"][copy - 1].get("source_divisor", 1)
            sources.append(source)
        assert geometric == {m: -8 * v for m, v in sources[1].items()}
        assert any(m not in sources[1] for m in sources[0])
        checks.append({"q": q, "theta_degree": degree, "primary_sha256": sha(primary),
                       "support": [len(x) for x in sources], "cyclic_phase": [-1],
                       "geometric_copy": 2, "geometric_ratio": -8,
                       "independent_mask": next(m for m in sorted(sources[0]) if m not in sources[1])})
    result = {"schema": "p06-grade12-q1-q2-cyclic-independent-audit-v1", "passed": True,
              "checks": checks,
              "scope": "All archived mask coefficients, D5 lowerings for q2, cyclic bridge, binary ABI, geometric ratio, and independence are checked. Physical Hom scale, constraints, and selector remain open."}
    out = BASE / "actual-image-curvature-fourform-grade12-q1-q2-cyclic-independent-audit.json"
    out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(out), [x["support"] for x in checks])


if __name__ == "__main__":
    main()
