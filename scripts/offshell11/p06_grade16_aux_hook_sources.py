#!/usr/bin/env python3
"""Exact grade-16 q4/q5 hook seeds and D5 longitudinal source payloads."""

from __future__ import annotations

import hashlib
import json
import math
import struct
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from generate_level18_direct_kernels import half_groups, highest, weight_basis
from p06_grade18_hook_highest_seeds import coefficient
from p06_grade20_q3_20100_longitudinal_export import fifth
from p06_psi_gamma_traceless_highest import WEIGHTS, source_step

P06 = ROOT / "docs/11d-offshell-work/P06"
DATA = ROOT / "data/eleven_dimensional_spinor_bridge"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def primitive(state: dict[int, int]) -> dict[int, int]:
    d = math.gcd(*state.values())
    return {m: v // d for m, v in state.items()}


def parse_seed(label: str, copy: int, dtype: str, source_basis: list[int]) -> tuple[dict[int, int], Path]:
    path = DATA / f"level18_{label}_highest_weight_kernel_{copy}.{dtype}"
    raw = path.read_bytes()
    fmt = "h" if dtype == "i16le" else "i"
    assert len(raw) == struct.calcsize("<" + fmt) * len(source_basis)
    values = struct.unpack("<" + fmt * len(source_basis), raw)
    return {m: int(v) for m, v in zip(source_basis, values) if v}, path


def save(path: Path, magic: bytes, state: dict[int, int]) -> None:
    path.write_bytes(magic + struct.pack("<I", len(state)) + b"".join(
        struct.pack("<Iq", m, v) for m, v in sorted(state.items())))


def derive(label: str, n: int, power: int, copies: int, dtype: str,
           paths: list[tuple[int, ...]], coefficients: list[int]) -> list[dict]:
    source_basis = weight_basis(18, highest(label), half_groups(0), half_groups(16))
    target_basis = weight_basis(n, highest(label), half_groups(0), half_groups(16))
    assert len(paths) == len(coefficients)
    out = []
    for copy in range(1, copies + 1):
        source, path = parse_seed(label, copy, dtype, source_basis)
        seed = {m: v for m in target_basis if (v := coefficient(m, source, power))}
        if not seed:
            out.append({"copy": copy, "seed_zero": True, "source_sha256": sha(path)})
            continue
        assert all(not source_step(seed, r, True) for r in range(5))
        seed = primitive(seed)
        vector = defaultdict(int)
        for lowering, c in zip(paths, coefficients):
            if not c:
                continue
            state = seed
            for r in lowering:
                state = source_step(state, r, False)
            for m, v in state.items():
                vector[m] += c*v
        vector = {m: v for m, v in vector.items() if v}
        assert vector
        assert all(not source_step(vector, r, True) for r in range(4)) and not fifth(vector)
        assert all(m.bit_count() == n and tuple(sum(WEIGHTS[i][a] for i in range(32) if m >> i & 1)
                                                   for a in range(5)) == (2,2,2,0,0)
                   for m in vector)
        vector = primitive(vector)
        seed_path = P06 / f"actual-image-curvature-fourform-grade16-aux-{label}-theta{n}-seed-copy{copy}.bin"
        desc_path = P06 / f"actual-image-curvature-fourform-grade16-aux-{label}-theta{n}-longitudinal-copy{copy}.bin"
        save(seed_path, b"P06G16H1", seed)
        save(desc_path, b"P06G16L1", vector)
        out.append({"copy": copy, "source_sha256": sha(path),
                    "seed_support": len(seed), "seed_first": list(min(seed.items())),
                    "seed_payload": str(seed_path.relative_to(ROOT)), "seed_sha256": sha(seed_path),
                    "descendant_support": len(vector), "descendant_first": list(min(vector.items())),
                    "descendant_payload": str(desc_path.relative_to(ROOT)), "descendant_sha256": sha(desc_path),
                    "five_D5_raising_checks": True})
    return out


def main() -> None:
    q4 = json.loads((P06 / "actual-image-curvature-fourform-grade18-q4-theta26-20010-longitudinal.json").read_text())
    q3_old = json.loads((P06 / "actual-image-curvature-fourform-grade20-q3-20100-pbw-path-basis.json").read_text())
    q3_coeff = json.loads((P06 / "actual-image-curvature-fourform-grade20-q3-20100-longitudinal.json").read_text())["integer_path_coefficients"]
    e4 = derive("20010", 24, 3, 4, "i32le", [tuple(x) for x in q4["final_paths"]], q4["integer_path_coefficients"])
    e5 = derive("20100", 26, 4, 3, "i16le", [tuple(x) for x in q3_old["final_paths"]], q3_coeff)
    report = {
        "schema": "p06-grade16-aux-hook-source-v1", "passed": True,
        "q4_20010": e4, "q5_20100": e5,
        "q4_field_pairing_reference": "+21 in H^3(V) tensor Lambda^3(V) on z^3 tensor B, archived grade18 q4 proof; target Hom scales free",
        "q5_nonzero_field_map_argument": "The strict regular q5 20100 source Hom is nonzero in the exact D4 inventory. At nonnull p, contraction i_p maps Lambda4 onto transverse Lambda3. If its longitudinal120 restriction vanished, Spin10 equivariance and nonnull orbit density would force the polynomial map to vanish identically. Thus the target 20100 D5 120 line is hit with a nonzero free scale.",
        "input_sha256": {
            str((P06 / "actual-image-curvature-fourform-grade18-q4-theta26-20010-longitudinal.json").relative_to(ROOT)): sha(P06 / "actual-image-curvature-fourform-grade18-q4-theta26-20010-longitudinal.json"),
            str((P06 / "actual-image-curvature-fourform-grade20-q3-20100-pbw-path-basis.json").relative_to(ROOT)): sha(P06 / "actual-image-curvature-fourform-grade20-q3-20100-pbw-path-basis.json"),
            str((P06 / "actual-image-curvature-fourform-grade20-q3-20100-longitudinal.json").relative_to(ROOT)): sha(P06 / "actual-image-curvature-fourform-grade20-q3-20100-longitudinal.json"),
        },
        "scope": "Exact B5 highest and D5 longitudinal target source lines only. q4 physical Clebsch uses archived +21 reference; q5 physical nonzero follows strict regular Hom/nonnull transverse irreducibility with free scale. No cyclic GPU, C_sigma, or selector inference.",
    }
    out = P06 / "actual-image-curvature-fourform-grade16-aux-hook-sources.json"
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(out, sha(out), [(x["copy"], x.get("descendant_support",0)) for x in e4], [(x["copy"], x.get("descendant_support",0)) for x in e5])


if __name__ == "__main__":
    main()
