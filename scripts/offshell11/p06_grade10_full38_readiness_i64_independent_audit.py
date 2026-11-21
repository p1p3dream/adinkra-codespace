#!/usr/bin/env python3
"""Independent full38 binary ABI, height inventory, and i64 bound audit."""

import hashlib
import json
import struct
import sys
from collections import Counter
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/offshell11"))
P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-curvature-fourform-grade10-full38-readiness-i64-independent-audit-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def reverse(mask):
    return int(f"{mask:032b}"[::-1], 2)


def main():
    import p06_grade10_h0_independent_audit as wick

    readiness_path = P06 / "actual-image-curvature-fourform-grade10-full38-payload-readiness-v2.json"
    bound_path = P06 / "actual-image-curvature-fourform-grade10-full38-i64-preflight.json"
    heights_path = P06 / "actual-image-curvature-fourform-grade10-height-formula-v3.json"
    hom_path = P06 / "actual-image-curvature-fourform-grade10-regular-hom-inventory.json"
    readiness, bounds, heights, hom = [json.loads(path.read_text()) for path in
                                       (readiness_path, bound_path, heights_path, hom_path)]
    assert all(item["passed"] for item in (readiness, bounds, hom))
    assert sha(readiness_path) == "a4df9be86f159faaea228de0daa39b5a82b2cf1b17d0738399a2067291c67c8b"
    assert sha(bound_path) == "808fed0b464515c4b6d095e94615f462c27f2375291daa7d8a0c3ae2af845767"
    assert readiness["payloads_present"] == 38 and readiness["payloads_missing"] == 0
    assert not readiness["missing_entries"] and len(readiness["entries"]) == 38
    assert len(bounds["entries"]) == 38 and bounds["source_count"] == 38
    expected = Counter({(row["momentum_degree"], row["theta"], row["irrep"], row["s_power"]):
                        row["hom_multiplicity"] for row in hom["complete_irrep_rows"]})
    actual = Counter((row["q"], row["theta"], row["spin11_type"], row["s_power"])
                     for row in readiness["entries"])
    assert actual == expected and sum(actual.values()) == 38
    height_by_key = {(row["q"], row["theta"], row["irrep"], row["s_power"]):
                     row["corrected_generic_first_height"] for row in heights["rows"]}
    assert len(height_by_key) == len(expected)
    bound_by_path = {row["payload"]: row for row in bounds["entries"]}
    assert len(bound_by_path) == 38
    max_membership = 0
    max_theta_abs = 0
    total_bytes = 0
    max_terms = 0
    payload_shas = {}
    for row in readiness["entries"]:
        path_string = row["expected_payload"]
        path = ROOT / path_string
        blob = path.read_bytes()
        assert blob[:8] == b"P06PSGH1" and sha(path) == row["payload_sha256"]
        count, = struct.unpack_from("<I", blob, 8)
        assert len(blob) == row["bytes"] == 12 + 12 * count
        assert count == row["terms"] and count <= 500000
        assert row["formal_degree"] == 32 - row["theta"]
        key = (row["q"], row["theta"], row["spin11_type"], row["s_power"])
        assert row["first_height"] == height_by_key[key]
        prior = -1
        source_max = 0
        theta_max = 0
        absolute_sum = 0
        for i in range(count):
            mask, coefficient = struct.unpack_from("<Iq", blob, 12 + 12 * i)
            assert mask > prior and mask.bit_count() == row["formal_degree"]
            assert coefficient != 0
            prior = mask
            source_max = max(source_max, abs(coefficient))
            transformed = coefficient
            for bit in range(32):
                if mask >> bit & 1:
                    transformed *= wick.metric(bit if bit < 16 else 31 - bit)
            theta_max = max(theta_max, abs(transformed))
            absolute_sum += abs(wick.term_prepare(reverse(mask), transformed)[3])
        expected_bound = bound_by_path[path_string]
        assert expected_bound["source_terms"] == count
        assert expected_bound["formal_degree"] == row["formal_degree"]
        assert expected_bound["source_max_abs"] == source_max
        assert expected_bound["theta_map_max_abs"] == theta_max
        assert expected_bound["absolute_wick_term_sum"] == absolute_sum
        assert expected_bound["image_i64_bound"] == absolute_sum * 4620 * 222
        membership = absolute_sum * 14400 * 222
        assert expected_bound["membership_i64_bound"] == membership
        assert membership < (1 << 63) - 1
        max_membership = max(max_membership, membership)
        max_theta_abs = max(max_theta_abs, theta_max)
        total_bytes += len(blob)
        max_terms = max(max_terms, count)
        payload_shas[path_string] = sha(path)
    assert max_membership == bounds["max_membership_i64_bound"]
    assert max_theta_abs == bounds["max_theta_map_source_abs"]
    assert total_bytes == readiness["present_payload_bytes"]
    assert (max_theta_abs <= 1000000) == bounds["legacy_cuda_source_cap_1000000_sufficient"]
    result = {
        "schema": "p06-grade10-full38-readiness-i64-independent-audit-v1",
        "passed": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (readiness_path, bound_path, heights_path, hom_path)},
        "payload_sha256": payload_shas,
        "complete_abstract_source_dimension": 38,
        "payloads_present": 38,
        "total_payload_bytes": total_bytes,
        "max_payload_terms": max_terms,
        "max_membership_i64_bound": max_membership,
        "i64_limit": (1 << 63) - 1,
        "max_theta_map_source_abs": max_theta_abs,
        "scope": "Independent binary ABI, corrected Hom/height inventory, and exact absolute-Wick-sum i64 bound for all38 available source streams. Assumes archived target block maximum222; source field normalization, GPU output/rank, C_sigma, and selector remain open.",
    }
    assert not OUT.exists(), f"Refusing to overwrite {OUT}"
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), total_bytes, max_membership, flush=True)


if __name__ == "__main__":
    main()
