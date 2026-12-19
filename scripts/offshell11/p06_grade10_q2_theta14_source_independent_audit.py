#!/usr/bin/env python3
"""Independent highest, PBW, and all-mask cyclic replay for q2 theta14."""

import hashlib
import json
import math
import struct
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-curvature-fourform-grade10-q2-theta14-source-independent-audit-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    blob = path.read_bytes()
    assert blob[:8] == b"P06PSGH1"
    n, = struct.unpack_from("<I", blob, 8)
    assert len(blob) == 12 + 12 * n
    return dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(n))


def reverse(mask):
    return int(f"{mask:032b}"[::-1], 2)


def main():
    import p06_grade10_q4_30100_source_independent_audit as prior
    from generate_level18_direct_kernels import half_groups, highest, weight_basis
    from p06_psi_gamma_traceless_highest import source_step
    from p06_curvature_fourform_theta28_scalar_gate import sign

    producer_path = P06 / "actual-image-curvature-fourform-grade10-q2-theta14-primitive-sources.json"
    old_00010_path = P06 / "actual-image-curvature-fourform-grade12-q2-theta16-00010-copies.json"
    old_10100_path = P06 / "actual-image-curvature-fourform-grade12-q2-theta16-10100-hook.json"
    recipe_path = P06 / "actual-image-a3-q1-hook-transverse-pbw.json"
    old_10100_audit_path = P06 / "actual-image-curvature-fourform-grade12-q2-theta16-10100-independent-audit.json"
    old_cyclic_audit_path = P06 / "actual-image-curvature-fourform-grade12-q1-q2-cyclic-independent-audit.json"
    files = [producer_path, old_00010_path, old_10100_path, recipe_path,
             old_10100_audit_path, old_cyclic_audit_path]
    producer, old_00010, old_10100, recipe, old_10100_audit, old_cyclic_audit = [
        json.loads(path.read_text()) for path in files]
    assert all(item["passed"] for item in
               (producer, old_00010, old_10100, old_10100_audit, old_cyclic_audit))
    assert len(producer["entries"]) == 3
    expression = recipe["pbw_expression"]
    denominator = math.lcm(*(term[2] for term in expression))
    assert denominator == 4
    integer_coeffs = [numerator * (denominator // divisor)
                      for _, numerator, divisor in expression]
    routes = [tuple(path) for path, _, _ in expression]
    entries = []
    sources = {}
    for item in producer["entries"]:
        label = "10100" if "10100" in item["name"] else "00010"
        basis = weight_basis(14, highest(label), half_groups(0), half_groups(16))
        archive = ROOT / item["archive"]
        blob = archive.read_bytes()
        assert len(blob) == 2 * len(basis)
        values = struct.unpack("<" + "h" * len(basis), blob)
        seed = {mask: value for mask, value in zip(basis, values) if value}
        assert len(seed) == item["highest_support"]
        assert all(not source_step(seed, root, True) for root in range(5))
        if label == "00010":
            positive = prior.descend(seed, [(3, 4)], [1], source_step)
        else:
            positive = prior.descend(seed, routes, integer_coeffs, source_step)
        divisor = math.gcd(*positive.values())
        positive = {mask: value // divisor for mask, value in positive.items()}
        assert divisor == item["D5_divisor"]
        assert len(positive) == item["D5_support"]
        assert all(not source_step(positive, root, True) for root in range(4))
        path = ROOT / item["payload"]
        cyclic = read(path)
        assert len(cyclic) == len(positive) and sha(path) == item["payload_sha256"]
        rebuilt = {}
        for mask, value in cyclic.items():
            old = reverse(mask ^ 0xffffffff)
            factor = 1  # theta14 reversal and the archived cyclic phase are both negative
            for i in range(32):
                if old >> i & 1:
                    factor *= sign(i)
            rebuilt[old] = factor * value
        assert rebuilt == positive
        assert item["cyclic_phase"] == [-1]
        sources[item["name"]] = positive
        files.extend((archive, path))
        entries.append({"name": item["name"], "highest_support": len(seed),
                        "D5_support": len(positive), "D5_divisor": divisor,
                        "cyclic_all_masks_equal": True})
        print(item["name"], len(positive), flush=True)
    a = sources["q2-theta14-00010-copy1"]
    b = sources["q2-theta14-00010-copy2"]
    mask, x, y = producer["two_copy_independence_witness"]
    assert (a.get(mask, 0), b.get(mask, 0)) == (x, y)
    assert bool(x) != bool(y)
    result = {
        "schema": "p06-grade10-q2-theta14-source-independent-audit-v1",
        "passed": True,
        "entries": entries,
        "two_copy_independence_witness": [mask, x, y],
        "physical_field_projection": "Archived q2 transverse Clebsch and nonzero p=z longitudinal contraction bound to grade12 independent audits; Hom scales free.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in files},
        "scope": "Independent three archived highest sources, D5 two-root/PBW descendants, and all-mask inverse cyclic equality. Null split jets, C_sigma, Fhat, and selector open.",
    }
    assert not OUT.exists(), f"Refusing to overwrite {OUT}"
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), flush=True)


if __name__ == "__main__":
    main()
