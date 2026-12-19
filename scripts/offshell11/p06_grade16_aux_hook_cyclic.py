#!/usr/bin/env python3
"""Contragredient and cyclic CUDA payloads for grade-16 q4/q5 hook lines."""

from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

from p06_curvature_fourform_theta28_scalar_gate import sign
from p06_psi_gamma_traceless_highest import WEIGHTS, source_step


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
SOURCE = P06 / "actual-image-curvature-fourform-grade16-aux-hook-sources.json"


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def reverse(x: int) -> int:
    return int(f"{x:032b}"[::-1], 2)


def metric(a: int) -> int:
    return 1 if ((a & 21).bit_count() + a.bit_count()) & 1 else -1


def weight(mask: int) -> tuple[int, ...]:
    return tuple(sum(WEIGHTS[i][a] for i in range(32) if mask >> i & 1) for a in range(5))


def convert(item: dict, label: str, degree: int) -> dict:
    p = ROOT / item["descendant_payload"]
    blob = p.read_bytes()
    assert sha(p) == item["descendant_sha256"] and blob[:8] == b"P06G16L1"
    n = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12*n
    source = dict(struct.unpack_from("<Iq", blob, 12 + 12*i) for i in range(n))
    assert len(source) == n and all(m.bit_count() == degree and weight(m) == (2,2,2,0,0) for m in source)
    opposite = {}
    for mask, value in source.items():
        factor = -1 if (degree*(degree-1)//2) & 1 else 1
        for i in range(32):
            if mask >> i & 1: factor *= sign(i)
        opposite[reverse(mask)] = factor*value
    assert len(opposite) == n and all(weight(m) == (-2,-2,-2,0,0) for m in opposite)
    assert all(not source_step(opposite, r, False) for r in range(4))
    gpu, phases = {}, set()
    for theta_mask, value in opposite.items():
        input_mask = theta_mask ^ 0xFFFFFFFF
        formal_mask = reverse(input_mask)
        d = formal_mask.bit_count()
        assert d == 32-degree
        bridge = -1 if (sum(i for i in range(32) if formal_mask >> i & 1) + d*(d+1)//2) & 1 else 1
        for i in range(32):
            if formal_mask >> i & 1: bridge *= sign(i)
        adapter = -1 if (d*(d-1)//2) & 1 else 1
        for i in range(32):
            if input_mask >> i & 1: adapter *= metric(i if i < 16 else 31-i)
        phase = bridge*adapter
        phases.add(phase)
        gpu[input_mask] = phase*value
    assert len(gpu) == n and all(m.bit_count() == d for m in gpu)
    out = P06 / f"actual-image-curvature-fourform-grade16-aux-{label}-theta{degree}-copy{item['copy']}-cyclic-gpu.bin"
    out.write_bytes(b"P06PSGH1" + struct.pack("<I", n) + b"".join(struct.pack("<Iq", m, v) for m,v in sorted(gpu.items())))
    return {"label": label, "copy": item["copy"], "theta_degree": degree, "formal_degree": d,
            "terms": n, "max_abs": max(map(abs,gpu.values())), "cyclic_phase_products": sorted(phases),
            "first_cell": list(min(gpu.items())), "payload": str(out.relative_to(ROOT)), "payload_sha256": sha(out)}


def main() -> None:
    d = json.loads(SOURCE.read_text())
    assert d["passed"]
    out = []
    for label, key, degree in (("20010", "q4_20010",24),("20100","q5_20100",26)):
        for item in d[key]:
            if not item.get("seed_zero"):
                out.append(convert(item,label,degree))
    assert len(out) == 3
    receipt = {"schema": "p06-grade16-aux-hook-cyclic-v1", "passed": True,
               "payloads": out, "input_sha256": {str(SOURCE.relative_to(ROOT)): sha(SOURCE)},
               "scope": "Three nonzero free-scale longitudinal q4/q5 hook target lines converted through exact contragredient C and cyclic-top GPU adapter. No C_sigma/Fhat/selector test."}
    p = P06 / "actual-image-curvature-fourform-grade16-aux-hook-cyclic.json"
    p.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(p,sha(p),[(x["label"],x["copy"],x["terms"],x["cyclic_phase_products"]) for x in out])


if __name__ == "__main__":
    main()
