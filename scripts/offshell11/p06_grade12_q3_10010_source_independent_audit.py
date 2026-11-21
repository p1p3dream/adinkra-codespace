#!/usr/bin/env python3
"""Independent E3/PBW/cyclic replay for q3 theta18 10010."""
from __future__ import annotations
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
from p06_grade18_q4_20010_longitudinal_export import field_combine, field_pair, field_step, fifth
from p06_grade12_q1_q2_cyclic_independent_audit import read_payload, sha, transport

BASE = ROOT / "docs/11d-offshell-work/P06"
ARCH = ROOT / "data/eleven_dimensional_spinor_bridge/level18_10010_highest_weight_kernel.i16le"
PRIMARY = BASE / "actual-image-curvature-fourform-grade12-q3-theta18-10010-hook.json"
OUT = BASE / "actual-image-curvature-fourform-grade12-q3-theta18-10010-independent-audit.json"


def main():
    receipt = json.loads(PRIMARY.read_text())
    seed_field = {((0, 0), (1, 2, 3)): -1, ((0, 1), (0, 2, 3)): 1,
                  ((0, 2), (0, 1, 3)): -1, ((0, 3), (0, 1, 2)): 1}
    assert all(not field_step(seed_field, r, True) for r in range(5))
    paths = [tuple(path) for path in receipt["D5_paths"]]
    coefficients = receipt["integer_path_coefficients"]
    assert len(paths) == len(coefficients) == 11
    field_columns = []
    for path in paths:
        field = seed_field
        for root in path:
            field = field_step(field, root, False)
        field_columns.append(field)
    field = field_combine(field_columns, coefficients)
    assert field and all(not field_step(field, r, True) for r in range(4))
    assert not fifth(field, field_step)
    physical = ((5, 5), (0, 1, 2))
    pairing, _ = field_pair(field, physical)
    assert field.get(physical) == receipt["physical_coordinate"] == 7
    assert str(pairing) == receipt["physical_opposite_pairing"] == "7/8"
    basis = weight_basis(18, highest("10010"), half_groups(0), half_groups(16))
    data = ARCH.read_bytes()
    assert len(data) == 2 * len(basis)
    values = struct.unpack("<" + "h" * len(basis), data)
    seed = {m: v for m, v in zip(basis, values) if v}
    assert len(seed) == receipt["archive_highest_support"]
    assert all(not source_step(seed, r, True) for r in range(5))
    out = defaultdict(int)
    for path, scale in zip(paths, coefficients):
        state = seed
        for root in path:
            state = source_step(state, root, False)
        for mask, value in state.items():
            out[mask] += scale * value
    out = {m: v for m, v in out.items() if v}
    assert out and all(not source_step(out, r, True) for r in range(4))
    assert not fifth(out, source_step)
    divisor = math.gcd(*out.values())
    out = {m: v // divisor for m, v in out.items()}
    payload, phases = transport(out, 18)
    path = ROOT / receipt["payload"]
    assert payload == read_payload(path)
    assert sha(path) == receipt["payload_sha256"]
    assert len(out) == receipt["D5_support"] == 276000
    assert divisor == receipt["D5_integer_divisor"]
    assert phases == receipt["cyclic_phase"] == [-1]
    result = {"schema": "p06-grade12-q3-10010-source-independent-audit-v1", "passed": True,
              "primary_sha256": sha(PRIMARY), "archive_sha256": sha(ARCH),
              "field_coordinate": field.get(physical), "field_opposite_pairing": str(pairing),
              "D5_source_support": len(out), "D5_divisor": divisor,
              "formal_degree": 14, "cyclic_phase": phases, "payload_sha256": sha(path),
              "scope": "Exact E3 field nonzero projection, archived highest, 11-path descendant, five D5 raises, all-mask cyclic payload. Constraints and selector remain open."}
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(out), pairing)


if __name__ == "__main__":
    main()
