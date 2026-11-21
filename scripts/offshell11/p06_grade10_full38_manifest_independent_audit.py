#!/usr/bin/env python3
"""Independent all-column source manifest and cyclic-phase audit."""

import hashlib
import json
import struct
import sys
from collections import Counter
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/offshell11"))
P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-curvature-fourform-grade10-full38-manifest-independent-audit-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    from p06_curvature_fourform_theta28_scalar_gate import sign
    from p06_grade10_h0_independent_audit import metric

    manifest_path = P06 / "actual-image-curvature-fourform-grade10-full38-source-manifest.json"
    readiness_path = P06 / "actual-image-curvature-fourform-grade10-full38-payload-readiness-v2.json"
    readiness_audit_path = P06 / "actual-image-curvature-fourform-grade10-full38-readiness-i64-independent-audit-v1.json"
    height_path = P06 / "actual-image-curvature-fourform-grade10-height-formula-v3.json"
    hom_path = P06 / "actual-image-curvature-fourform-grade10-regular-hom-inventory.json"
    manifest, readiness, readiness_audit, height, hom = [
        json.loads(path.read_text()) for path in
        (manifest_path, readiness_path, readiness_audit_path, height_path, hom_path)]
    assert all(item["passed"] for item in (manifest, readiness, readiness_audit, hom))
    assert sha(manifest_path) == "1c4f616d2a8adcfb00a8ddc73112375a59e91674ab303813498c60b3a83e07b2"
    assert len(manifest["ordered_columns"]) == manifest["complete_strict_regular_source_dimension"] == 38
    assert manifest["cyclic_phase_all"] == -1
    assert manifest["required_cuda_source_abs_cap"] == 20000000
    assert manifest["max_theta_map_abs"] == readiness_audit["max_theta_map_source_abs"]
    assert manifest["max_membership_i64_absolute_sum_bound"] == readiness_audit["max_membership_i64_bound"]
    assert manifest["max_payload_terms"] == readiness_audit["max_payload_terms"]
    assert [(row["payload"], row["payload_sha256"], row["terms"], row["formal_degree"],
             row["first_height"]) for row in manifest["ordered_columns"]] == [
             (row["expected_payload"], row["payload_sha256"], row["terms"],
              row["formal_degree"], row["first_height"]) for row in readiness["entries"]]
    for relative, digest in manifest["input_sha256"].items():
        assert sha(ROOT / relative) == digest
    expected = Counter({(row["momentum_degree"], row["theta"], row["irrep"], row["s_power"]):
                        row["hom_multiplicity"] for row in hom["complete_irrep_rows"]})
    actual = Counter((row["q"], row["theta_degree"], row["spin11_type"], row["s_power"])
                     for row in manifest["ordered_columns"])
    assert actual == expected
    height_by_key = {(row["q"], row["theta"], row["irrep"], row["s_power"]):
                     row["corrected_generic_first_height"] for row in height["rows"]}
    negative_factor_mask = 0
    for j in range(32):
        factor = (-1 if j & 1 else 1) * sign(31 - j)
        factor *= metric(j if j < 16 else 31 - j)
        if factor == -1:
            negative_factor_mask |= 1 << j
    terms_checked = 0
    for row in manifest["ordered_columns"]:
        key = (row["q"], row["theta_degree"], row["spin11_type"], row["s_power"])
        assert row["first_height"] == height_by_key[key]
        assert row["formal_degree"] == 32 - row["theta_degree"]
        assert row["cyclic_phase"] == -1
        path = ROOT / row["payload"]
        assert sha(path) == row["payload_sha256"]
        blob = path.read_bytes()
        assert blob[:8] == b"P06PSGH1"
        count, = struct.unpack_from("<I", blob, 8)
        assert count == row["terms"] and len(blob) == 12 + 12 * count
        for i in range(count):
            mask, value = struct.unpack_from("<Iq", blob, 12 + 12 * i)
            assert value and mask.bit_count() == row["formal_degree"]
            phase = -1 if (mask & negative_factor_mask).bit_count() & 1 else 1
            assert phase == -1
        terms_checked += count
    assert manifest["required_cuda_source_abs_cap"] > manifest["max_theta_map_abs"]
    result = {
        "schema": "p06-grade10-full38-manifest-independent-audit-v1",
        "passed": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (manifest_path, readiness_path, readiness_audit_path,
                          height_path, hom_path)},
        "complete_source_dimension": 38,
        "all_payload_terms_phase_checked": terms_checked,
        "cyclic_phase": -1,
        "negative_single_bit_phase_mask": negative_factor_mask,
        "corrected_height_multiplicities": dict(Counter(row["first_height"] for row in manifest["ordered_columns"])),
        "required_cuda_source_abs_cap": manifest["required_cuda_source_abs_cap"],
        "scope": "Independent complete38 source manifest, provenance hash bindings, Hom/s-dressing heights, and every formal payload mask cyclic phase. Source field normalization beyond bound primitive audits, GPU C_sigma/Fhat rank, and selector remain open.",
    }
    assert not OUT.exists(), f"Refusing to overwrite {OUT}"
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), terms_checked, flush=True)


if __name__ == "__main__":
    main()
