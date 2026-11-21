#!/usr/bin/env python3
"""Exact 50100 theta18 source descendant and cyclic GPU payload."""

import hashlib
import json
import math
import struct
from pathlib import Path

from p06_grade8_primitive_longitudinal_stage_v1 import descend
from p06_grade18_q4_20010_longitudinal_export import fifth
from p06_grade20_q3_20100_cyclic_payload import weight
from p06_psi_gamma_traceless_highest import source_step
from p06_grade12_cyclic_generic import to_cuda

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = P06 / "actual-image-curvature-fourform-grade6-complete18-highest-manifest-v1.json"
PATHS = P06 / "actual-image-curvature-fourform-grade6-q6-50100-field-path-preflight-v1.json"
FIELD = P06 / "actual-image-curvature-fourform-grade6-q6-50100-field-exact-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade6-q6-50100-longitudinal-v1.json"
PAYLOAD = P06 / "actual-image-curvature-fourform-grade6-q6-theta18-50100-copy1-longitudinal-v1.bin"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    manifest, paths, field = [json.loads(path.read_text())
                              for path in (MANIFEST, PATHS, FIELD)]
    assert all(item["passed"] for item in (manifest, paths, field))
    item = next(item for item in manifest["entries"]
                if (item["theta"], item["irrep"], item["copy"]) == (18, "50100", 1))
    highest_path = ROOT / item["payload"]
    blob = highest_path.read_bytes()
    assert blob[:8] == b"P06G06H1" and sha(highest_path) == item["payload_sha256"]
    count = struct.unpack_from("<I", blob, 8)[0]
    seed = dict(struct.unpack_from("<Iq", blob, 12 + 12*i) for i in range(count))
    assert len(seed) == count == 80
    assert all(not source_step(seed, root, True) for root in range(5))
    routes = [tuple(path) for path in paths["final_paths"]]
    coefficients = field["integer_path_coefficients"]
    assert len(routes) == len(coefficients) == 158
    state, max_support = descend(seed, routes, coefficients)
    assert state and all(mask.bit_count() == 18 and weight(mask) == (2,2,2,0,0)
                         for mask in state)
    assert all(not source_step(state, root, True) for root in range(4))
    assert not fifth(state, source_step)
    divisor = math.gcd(*state.values())
    assert divisor
    state = {mask: value // divisor for mask, value in state.items()}
    cyclic, phase = to_cuda(state, 18)
    assert phase == [-1] and len(cyclic) == len(state)
    absolute = sum(map(abs, cyclic.values()))
    bound = 14400 * absolute
    assert bound < 2**63 - 1
    PAYLOAD.write_bytes(b"P06PSGH1" + struct.pack("<I", len(cyclic)) +
                        b"".join(struct.pack("<Iq", mask, value)
                                 for mask, value in sorted(cyclic.items())))
    report = {"schema": "p06-grade6-q6-50100-longitudinal-v1", "passed": True,
              "q": 6, "theta": 18, "irrep": "50100", "copy": 1,
              "highest_terms": len(seed), "D5_paths": len(routes),
              "D5_max_path_support": max_support, "D5_support": len(state),
              "D5_gcd_divisor": divisor, "cyclic_terms": len(cyclic),
              "cyclic_phase": phase, "cyclic_absolute_sum": absolute,
              "conditional_i64_bound_14400": bound,
              "physical_field_pairing": field["physical_z5_B_opposite_invariant_pairing"],
              "payload": str(PAYLOAD.relative_to(ROOT)), "payload_sha256": sha(PAYLOAD),
              "payload_bytes": PAYLOAD.stat().st_size,
              "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                               for path in (MANIFEST, PATHS, FIELD, highest_path)},
              "scope": "Exact 50100 theta18 highest-to-D5-to-cyclic source with nonzero abstract field pairing and conditional i64 bound. Complete grade-six payload manifest, dressed normalization, GPU C/Fhat and selector remain open."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(cyclic), bound)


if __name__ == "__main__":
    main()
