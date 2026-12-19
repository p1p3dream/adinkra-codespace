#!/usr/bin/env python3
"""Guarded exact D5/cyclic export for available grade-six primitive recipes."""

import argparse
import hashlib
import json
import math
import shutil
import struct
from pathlib import Path

from p06_grade8_primitive_longitudinal_stage_v1 import descend, paths_for
from p06_grade18_q4_20010_longitudinal_export import fifth
from p06_grade20_q3_20100_cyclic_payload import weight
from p06_psi_gamma_traceless_highest import source_step
from p06_grade12_cyclic_generic import to_cuda

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = P06 / "actual-image-curvature-fourform-grade6-complete18-highest-manifest-v1.json"
I64_LIMIT = 2**63 - 1
MIN_FREE_DISK = 8_000_000_000


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_highest(path):
    blob = path.read_bytes()
    assert blob[:8] == b"P06G06H1"
    count = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * count
    rows = [struct.unpack_from("<Iq", blob, 12 + 12*i) for i in range(count)]
    assert rows == sorted(rows) and len(dict(rows)) == count
    return dict(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("q", type=int)
    args = parser.parse_args()
    assert 2 <= args.q <= 6
    receipt = P06 / f"actual-image-curvature-fourform-grade6-q{args.q}-primitive-longitudinal-stage-v1.json"
    assert not receipt.exists()
    manifest = json.loads(MANIFEST.read_text())
    assert manifest["passed"] and len(manifest["entries"]) == 18
    entries = [item for item in manifest["entries"]
               if (item["theta"] - 6) // 2 == args.q and item["irrep"] != "50100"]
    assert entries
    if args.q == 6:
        assert len(entries) == 2 and all(item["irrep"] == "40010" for item in entries)
    bindings = {str(MANIFEST.relative_to(ROOT)): sha(MANIFEST)}
    outputs = []
    for entry in entries:
        assert shutil.disk_usage(ROOT).free > MIN_FREE_DISK
        theta, label, copy = entry["theta"], entry["irrep"], entry["copy"]
        highest_path = ROOT / entry["payload"]
        assert sha(highest_path) == entry["payload_sha256"]
        seed = read_highest(highest_path)
        assert len(seed) == entry["highest_terms"]
        assert all(not source_step(seed, root, True) for root in range(5))
        paths, coefficients, recipes = paths_for(label)
        for path in recipes:
            bindings[str(path.relative_to(ROOT))] = sha(path)
        state, max_path_support = descend(seed, paths, coefficients)
        assert state and all(mask.bit_count() == theta and weight(mask) == (2,2,2,0,0)
                             for mask in state)
        assert all(not source_step(state, root, True) for root in range(4))
        assert not fifth(state, source_step)
        divisor = math.gcd(*state.values())
        assert divisor
        state = {mask: value // divisor for mask, value in state.items()}
        cyclic, phase = to_cuda(state, theta)
        assert phase == [-1] and len(cyclic) == len(state)
        absolute = sum(map(abs, cyclic.values()))
        bound = 14400 * absolute
        assert bound < I64_LIMIT, (theta, label, copy, bound)
        path = P06 / (f"actual-image-curvature-fourform-grade6-q{args.q}-theta{theta}-"
                      f"{label}-copy{copy}-longitudinal-v1.bin")
        assert not path.exists()
        path.write_bytes(b"P06PSGH1" + struct.pack("<I", len(cyclic)) +
                         b"".join(struct.pack("<Iq", mask, value)
                                  for mask, value in sorted(cyclic.items())))
        bindings[str(highest_path.relative_to(ROOT))] = sha(highest_path)
        outputs.append({"q": args.q, "theta": theta, "irrep": label, "copy": copy,
                        "highest_terms": len(seed), "D5_path_count": len(paths),
                        "D5_max_path_support": max_path_support,
                        "D5_support": len(state), "D5_gcd_divisor": divisor,
                        "cyclic_terms": len(cyclic), "cyclic_absolute_sum": absolute,
                        "conditional_i64_bound_14400": bound,
                        "cyclic_first_cell": list(min(cyclic.items())),
                        "payload": str(path.relative_to(ROOT)),
                        "payload_sha256": sha(path), "payload_bytes": path.stat().st_size})
        print(label, copy, len(cyclic), bound, flush=True)
    report = {"schema": "p06-grade6-primitive-longitudinal-stage-v1",
              "passed": True, "q": args.q, "channels": len(outputs), "entries": outputs,
              "total_payload_bytes": sum(item["payload_bytes"] for item in outputs),
              "input_sha256": bindings,
              "scope": "Guarded exact grade-six primitive D5-to-cyclic source export for available recipes, with raising checks and conditional 14400-times-absolute-sum i64 bound. The q6 50100 route, physical field factors, full GPU capacity, C/Fhat and selector remain open."}
    receipt.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(receipt))


if __name__ == "__main__":
    main()
