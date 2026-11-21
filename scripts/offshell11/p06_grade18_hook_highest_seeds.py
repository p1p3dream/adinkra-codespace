#!/usr/bin/env python3
"""Exact Lefschetz highest seeds for both grade18 regular hook channels."""
from __future__ import annotations

import hashlib
import itertools
import json
import math
import struct
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from generate_level18_direct_kernels import half_groups, highest, weight_basis
from p06_psi_gamma_traceless_highest import WEIGHTS, source_step

BASE = ROOT / "data/eleven_dimensional_spinor_bridge"
OUT = ROOT / "docs/11d-offshell-work/P06"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def wedge_sign(left: int, right: int) -> int:
    assert not left & right
    crossings = sum((right & ((1 << a) - 1)).bit_count()
                    for a in range(32) if left >> a & 1)
    return -1 if crossings & 1 else 1


def coefficient(output: int, source: dict[int, int], power: int) -> int:
    paired = [i for i in range(16) if output >> i & 1 and output >> (31 - i) & 1]
    total = 0
    for subset in itertools.combinations(paired, power):
        left = sum((1 << i) | (1 << (31 - i)) for i in subset)
        base = output ^ left
        value = source.get(base, 0)
        if value:
            phase = -1 if sum((i & 21).bit_count() for i in subset) & 1 else 1
            total += phase * wedge_sign(left, base) * value
    return total


def derive(label: str, target_level: int, power: int, copy_count: int, dtype: str) -> dict:
    source_basis = weight_basis(18, highest(label), half_groups(0), half_groups(16))
    target_basis = weight_basis(target_level, highest(label), half_groups(0), half_groups(16))
    vectors = []
    bindings = {}
    for copy in range(1, copy_count + 1):
        path = BASE / f"level18_{label}_highest_weight_kernel_{copy}.{dtype}"
        blob = path.read_bytes()
        fmt = "h" if dtype == "i16le" else "i"
        assert len(blob) == struct.calcsize("<" + fmt) * len(source_basis)
        values = struct.unpack("<" + fmt * len(source_basis), blob)
        source = {mask: value for mask, value in zip(source_basis, values) if value}
        out = {mask: value for mask in target_basis
               if (value := coefficient(mask, source, power))}
        assert all(not source_step(out, root, True) for root in range(5))
        assert all(mask.bit_count() == target_level and
                   tuple(sum(WEIGHTS[i][axis] for i in range(32) if mask >> i & 1)
                         for axis in range(5)) == highest(label) for mask in out)
        vectors.append(out)
        bindings[str(path.relative_to(ROOT))] = sha(path)
    nonzero = [v for v in vectors if v]
    assert nonzero
    anchor = nonzero[0]
    ratios = []
    for v in vectors:
        if not v:
            ratios.append("0")
            continue
        assert set(v) == set(anchor)
        key = min(anchor)
        ratio = Fraction(v[key], anchor[key])
        assert all(Fraction(v[k], anchor[k]) == ratio for k in anchor)
        ratios.append(str(ratio))
    divisor = math.gcd(*anchor.values())
    primitive = {mask: value // divisor for mask, value in anchor.items()}
    payload = OUT / f"actual-image-curvature-fourform-grade18-{label}-theta{target_level}-highest.bin"
    payload.write_bytes(b"P06G18H1" + struct.pack("<I", len(primitive)) +
                        b"".join(struct.pack("<Iq", mask, value)
                                 for mask, value in sorted(primitive.items())))
    return {"label": label, "target_level": target_level, "power": power,
            "source_weight_basis": len(source_basis), "target_weight_basis": len(target_basis),
            "copy_ratios": ratios, "support": len(primitive),
            "max_abs": max(map(abs, primitive.values())),
            "payload": str(payload.relative_to(ROOT)), "payload_sha256": sha(payload),
            "first": list(min(primitive.items())), "input_sha256": bindings}


def main() -> None:
    seeds = [derive("20100", 24, 3, 3, "i16le"),
             derive("20010", 26, 4, 4, "i32le")]
    receipt = {
        "schema": "p06-grade18-hook-highest-seeds-v1", "passed": True,
        "seeds": seeds,
        "scope": "Two exactly raised B5 highest source vectors only. D5 longitudinal descendants, physical Clebsch, cyclic payload, C_sigma, and selector remain open.",
    }
    path = OUT / "actual-image-curvature-fourform-grade18-hook-highest-seeds.json"
    path.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(path))


if __name__ == "__main__":
    main()
