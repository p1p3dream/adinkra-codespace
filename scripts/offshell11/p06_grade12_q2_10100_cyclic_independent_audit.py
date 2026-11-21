#!/usr/bin/env python3
"""Independent three-path and cyclic audit of the grade12 q2 10100 source."""
from __future__ import annotations
import hashlib
import json
import math
import struct
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "scripts/offshell11"))
from generate_level18_direct_kernels import half_groups, highest, weight_basis
from p06_psi_gamma_traceless_highest import source_step
from p06_grade12_q1_q2_cyclic_independent_audit import read_payload, transport, sha

BASE = ROOT / "docs/11d-offshell-work/P06"
ARCH = ROOT / "data/eleven_dimensional_spinor_bridge/level16_10100_highest_weight_kernel.i16le"
PRIMARY = BASE / "actual-image-curvature-fourform-grade12-q2-theta16-10100-hook.json"
RECIPE = BASE / "actual-image-a3-q1-hook-transverse-pbw.json"
OUT = BASE / "actual-image-curvature-fourform-grade12-q2-theta16-10100-independent-audit.json"


def main():
    primary = json.loads(PRIMARY.read_text())
    recipe = json.loads(RECIPE.read_text())
    basis = weight_basis(16, highest("10100"), half_groups(0), half_groups(16))
    assert len(basis) == primary["source_weight_basis_columns"]
    raw = ARCH.read_bytes()
    values = struct.unpack("<" + "h" * len(basis), raw)
    seed = {m: v for m, v in zip(basis, values) if v}
    assert len(seed) == primary["source_highest_support"]
    assert all(not source_step(seed, r, True) for r in range(5))
    expression = recipe["pbw_expression"]
    assert expression == primary["pbw_expression"]
    common = math.lcm(*(den for _, _, den in expression))
    image = defaultdict(int)
    sizes = []
    for word, numerator, denominator in expression:
        state = seed
        for root in word:
            state = source_step(state, root, False)
        sizes.append(len(state))
        for mask, value in state.items():
            image[mask] += numerator * (common // denominator) * value
    image = {m: v for m, v in image.items() if v}
    assert image and all(not source_step(image, r, True) for r in range(4))
    # D5 final simple root is the Serre combination used by the archive.
    from p06_grade18_q4_20010_longitudinal_export import fifth
    assert not fifth(image, source_step)
    divisor = math.gcd(*image.values())
    state = {m: v // divisor for m, v in image.items()}
    payload, phases = transport(state, 16)
    path = ROOT / primary["payload"]
    assert payload == read_payload(path)
    assert sha(path) == primary["payload_sha256"]
    assert len(state) == primary["D5_support"] == 409732
    assert divisor == primary["D5_integer_divisor"] == 2
    assert phases == primary["cyclic_phase"] == [-1]
    result = {"schema": "p06-grade12-q2-10100-cyclic-independent-audit-v1", "passed": True,
              "primary_sha256": sha(PRIMARY), "archive_sha256": sha(ARCH),
              "recipe_sha256": sha(RECIPE), "source_support": len(seed),
              "path_supports": sizes, "D5_support": len(state),
              "D5_divisor": divisor, "formal_degree": 16,
              "cyclic_phase": phases, "payload_sha256": sha(path),
              "scope": "Exact three-path PBW, all five D5 raising checks, all-mask cyclic and binary ABI. Physical field scale, constraints, image, and selector remain open."}
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), sizes)


if __name__ == "__main__":
    main()
