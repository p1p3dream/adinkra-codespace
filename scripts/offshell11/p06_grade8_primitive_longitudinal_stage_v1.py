#!/usr/bin/env python3
"""Guarded, one-q-at-a-time exact D5/cyclic export for grade-eight primitives."""

import argparse
import hashlib
import json
import math
import shutil
import struct
from collections import Counter, defaultdict
from pathlib import Path

from p06_grade12_cyclic_generic import to_cuda
from p06_grade18_q4_20010_longitudinal_export import fifth
from p06_grade20_q3_20100_cyclic_payload import weight
from p06_psi_gamma_traceless_highest import source_step

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = P06 / "actual-image-curvature-fourform-grade8-complete18-highest-manifest-v1.json"
MAX_TERMS = 2_000_000
MIN_FREE_DISK = 8_000_000_000
I64_LIMIT = 2**63-1
TARGET_BLOCK_BOUND = 14_400

RECIPES = {
    "00010": ("actual-image-curvature-fourform-grade10-q2-theta14-primitive-sources.json", None, None),
    "10010": ("actual-image-curvature-fourform-grade12-q3-theta18-10010-hook.json", "D5_paths", "integer_path_coefficients"),
    "20100": ("actual-image-curvature-fourform-grade20-q3-20100-longitudinal.json", "actual-image-curvature-fourform-grade20-q3-20100-pbw-path-basis.json", "integer_path_coefficients"),
    "20010": ("actual-image-curvature-fourform-grade18-q4-theta26-20010-longitudinal.json", "final_paths", "integer_path_coefficients"),
    "30100": ("actual-image-curvature-fourform-grade14-q4-theta22-30100-source.json", "D5_paths", "integer_path_coefficients"),
    "30010": ("actual-image-curvature-fourform-grade14-q5-theta24-30010-source.json", "D5_paths", "integer_path_coefficients"),
    "40100": ("actual-image-curvature-fourform-grade12-q5-theta22-40100-aux-field-seed.json", "field_D5_paths", "field_D5_path_coefficients"),
    "40010": ("actual-image-curvature-fourform-grade10-q6-theta22-40010-field-pairing-preflight.json", "final_paths", "integer_path_coefficients"),
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_highest(path):
    blob = path.read_bytes()
    assert blob[:8] == b"P06G08H1"
    n = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12+12*n
    state = dict(struct.unpack_from("<Iq", blob, 12+12*i) for i in range(n))
    assert len(state) == n
    return state


def paths_for(label):
    name, path_key, coefficient_key = RECIPES[label]
    main = P06 / name
    receipt = json.loads(main.read_text())
    assert receipt["passed"]
    files = [main]
    if label == "00010":
        return [(3, 4)], [1], files
    if label == "20100":
        basis = P06 / path_key
        b = json.loads(basis.read_text())
        paths = b["final_paths"]
        coefficients = receipt[coefficient_key]
        files.append(basis)
    else:
        paths = receipt[path_key]
        coefficients = receipt[coefficient_key]
    assert paths and len(paths) == len(coefficients)
    return [tuple(p) for p in paths], coefficients, files


def descend(seed, paths, coefficients):
    remaining = Counter(path[:depth] for path in paths for depth in range(1, len(path)+1))
    cache = {(): seed}
    result = defaultdict(int)
    max_path_support = 0
    for path, coefficient in zip(paths, coefficients):
        for depth in range(1, len(path)+1):
            prefix = path[:depth]
            if prefix not in cache:
                cache[prefix] = source_step(cache[prefix[:-1]], prefix[-1], False)
        child = cache[path]
        max_path_support = max(max_path_support, len(child))
        if coefficient:
            for mask, value in child.items():
                result[mask] += coefficient*value
        if len(result) > MAX_TERMS:
            raise RuntimeError("uncombined D5 support guard exceeded")
        for depth in range(len(path), 0, -1):
            prefix = path[:depth]
            remaining[prefix] -= 1
            if not remaining[prefix]:
                del cache[prefix]
    return {mask: value for mask, value in result.items() if value}, max_path_support


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("q", type=int)
    args = parser.parse_args()
    assert 2 <= args.q <= 6
    receipt_path = P06 / f"actual-image-curvature-fourform-grade8-q{args.q}-primitive-longitudinal-stage-v1.json"
    assert not receipt_path.exists()
    manifest = json.loads(MANIFEST.read_text())
    assert manifest["passed"]
    entries = [entry for entry in manifest["entries"] if
               (entry["theta"]-8)//2 == args.q]
    assert entries and sum(len([e for e in manifest["entries"] if e["theta"] == 8+2*q])
                           for q in range(1,7)) == 18
    outputs = []
    bindings = {str(MANIFEST.relative_to(ROOT)): sha(MANIFEST)}
    for entry in entries:
        assert shutil.disk_usage(ROOT).free > MIN_FREE_DISK
        theta, label, copy = entry["theta"], entry["irrep"], entry["copy"]
        highest_path = ROOT / entry["highest_payload"]
        assert sha(highest_path) == entry["highest_payload_sha256"]
        seed = read_highest(highest_path)
        assert all(not source_step(seed, r, True) for r in range(5))
        paths, coefficients, recipes = paths_for(label)
        for path in recipes:
            bindings[str(path.relative_to(ROOT))] = sha(path)
        state, max_path_support = descend(seed, paths, coefficients)
        assert state and len(state) <= MAX_TERMS
        assert all(mask.bit_count() == theta and weight(mask) == (2,2,2,0,0) for mask in state)
        assert all(not source_step(state, r, True) for r in range(4))
        assert not fifth(state, source_step)
        divisor = math.gcd(*state.values())
        assert divisor
        state = {mask: value//divisor for mask, value in state.items()}
        cyclic, phases = to_cuda(state, theta)
        assert phases == [-1] and len(cyclic) == len(state)
        absolute_sum = sum(map(abs, cyclic.values()))
        bound = TARGET_BLOCK_BOUND * absolute_sum
        assert bound < I64_LIMIT, (theta, label, copy, bound)
        path = P06 / (f"actual-image-curvature-fourform-grade8-q{args.q}-theta{theta}-"
                      f"{label}-copy{copy}-longitudinal-v1.bin")
        assert not path.exists()
        path.write_bytes(b"P06PSGH1" + struct.pack("<I", len(cyclic))+
                         b"".join(struct.pack("<Iq", mask, value)
                                  for mask, value in sorted(cyclic.items())))
        bindings[str(highest_path.relative_to(ROOT))] = sha(highest_path)
        outputs.append({"q": args.q, "theta": theta, "irrep": label, "copy": copy,
                        "highest_terms": len(seed), "D5_path_count": len(paths),
                        "D5_max_path_support": max_path_support,
                        "D5_support": len(state), "D5_gcd_divisor": divisor,
                        "cyclic_terms": len(cyclic), "cyclic_absolute_sum": absolute_sum,
                        "conditional_i64_bound_14400": bound,
                        "cyclic_first_cell": list(min(cyclic.items())),
                        "payload": str(path.relative_to(ROOT)),
                        "payload_sha256": sha(path), "payload_bytes": path.stat().st_size})
        print(label, copy, len(cyclic), bound, flush=True)
    report = {"schema": "p06-grade8-primitive-longitudinal-stage-v1", "passed": True,
              "q": args.q, "channels": len(outputs), "entries": outputs,
              "total_payload_bytes": sum(e["payload_bytes"] for e in outputs),
              "input_sha256": bindings,
              "scope": "Guarded exact primitive highest-to-D5-to-cyclic source export, all-five/four raising and fifth-root checks, per-source 2M-term and conditional 14,400-times-absolute-sum i64 bounds. Field Clebsch and complete grade-eight C/Fhat/selector remain open; conditional i64 bound is not a full GPU capacity proof."}
    receipt_path.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(sha(receipt_path))


if __name__ == "__main__":
    main()
