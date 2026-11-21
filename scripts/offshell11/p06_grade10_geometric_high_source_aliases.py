#!/usr/bin/env python3
"""Immutable high-grade geometric source aliases for the grade-ten family."""

import hashlib
import json
import struct
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-curvature-fourform-grade10-high-geometric-source-aliases.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    manifest_path = P06 / "actual-image-curvature-fourform-grade14-regular-source-manifest.json"
    cyclic_path = P06 / "actual-image-curvature-fourform-grade14-geometric-cyclic-independent-audit.json"
    hom_path = P06 / "actual-image-curvature-fourform-grade10-regular-hom-inventory.json"
    manifest, cyclic, hom = [json.loads(path.read_text()) for path in
                             (manifest_path, cyclic_path, hom_path)]
    assert cyclic["passed"] and hom["passed"] and hom["source_dimension"] == 38
    source_by_name = {row["name"]: row for row in manifest["geometric_calibration_columns"]}
    cyclic_by_name = {row["name"]: row for row in cyclic["payloads"]}
    specs = [
        (22, 2, 26, "00010", 6, 2, "q6-theta26-00010"),
        (26, 1, 28, "00100", 7, 3, "q7-theta28-00100"),
        (26, 2, 30, "00010", 8, 3, "q8-theta30-00010"),
    ]
    outputs = []
    for grade, base_q, theta, label, old_q, old_s, name in specs:
        old = source_by_name[name]
        cyclic_record = cyclic_by_name[name]
        assert old["theta_degree"] == theta and old["irrep"] == label
        assert old["momentum_degree"] == old_q and old["s_power"] == old_s
        assert old_q - base_q == 2 * old_s
        assert cyclic_record["payload_sha256"] == old["payload_sha256"]
        assert cyclic_record["terms"] == old["terms"]
        target_q = base_q + (grade - 10) // 2
        expected_s = (grade - 10) // 4
        assert (grade - 10) % 4 == 0 and target_q - base_q == 2 * expected_s
        hom_rows = [row for row in hom["complete_irrep_rows"]
                    if row["momentum_degree"] == target_q and row["theta"] == theta
                    and row["irrep"] == label and row["s_power"] == expected_s]
        assert len(hom_rows) == 1 and hom_rows[0]["hom_multiplicity"] == 1
        original = ROOT / old["payload"]
        blob = original.read_bytes()
        assert blob[:8] == b"P06PSGH1" and sha(original) == old["payload_sha256"]
        n, = struct.unpack_from("<I", blob, 8)
        assert n == old["terms"] and len(blob) == 12 + 12 * n
        assert all(struct.unpack_from("<I", blob, 12 + 12 * i)[0].bit_count() == 32 - theta
                   for i in range(n))
        alias = P06 / f"actual-image-curvature-fourform-grade{grade}-q{base_q}-theta{theta}-{label}-geometric-longitudinal.bin"
        assert not alias.exists(), f"Refusing to overwrite {alias}"
        alias.write_bytes(blob)
        assert alias.read_bytes() == blob
        outputs.append({
            "base_grade": grade, "base_q": base_q, "grade10_q": target_q,
            "grade10_explicit_s_power": expected_s, "theta_degree": theta,
            "irrep": label, "terms": n, "source_grade14_name": name,
            "source_payload": old["payload"], "source_sha256": sha(original),
            "alias_payload": str(alias.relative_to(ROOT)), "alias_sha256": sha(alias),
            "byte_identical": True,
        })
    report = {
        "schema": "p06-grade10-high-geometric-source-aliases-v1",
        "passed": True,
        "entries": outputs,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (manifest_path, cyclic_path, hom_path)},
        "scope": "Three byte-identical geometric high-grade longitudinal sources retyped at grade22/26 and s-dressed into grade10. Existing all-mask cyclic audit bound; free Hom scale remains. C_sigma, Fhat, and selector untested.",
    }
    assert not OUT.exists(), f"Refusing to overwrite {OUT}"
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), flush=True)


if __name__ == "__main__":
    main()
