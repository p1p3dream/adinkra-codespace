#!/usr/bin/env python3
"""Character and radical-support preflight for the j5 first-lift block."""

from hashlib import sha256
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    prepath = BASE / "theta12_lift_preflight.json"
    gatepath = BASE / "theta10_whole50_full_j4_gate_v3.json"
    scalarpath = BASE / "theta10_j3_scalar_46d_v1.json"
    pre = json.loads(prepath.read_text())
    gate = json.loads(gatepath.read_text())
    scalar = json.loads(scalarpath.read_text())
    target = pre["theta11_target_by_radical_degree"][5]
    source5 = pre["theta12_source_by_radical_degree"][5]
    source6 = pre["theta12_source_by_radical_degree"][6]
    assert target == {"16": 24, "128": 65, "W320_singlets": 226}
    assert source5["physical_total"] == 183
    assert source6 == {"36": 34, "84": 51, "126": 65, "physical_total": 201}
    assert gate["j4_necessary_liftable_dimension"] == 46
    assert scalar["passed"] and scalar["j3_scalar_rank"] == 2
    report = {
        "schema": "direct-splitting-fourform330-theta12-j5-preflight-v1",
        "passed": True,
        "leading_necessary_space_dimension": 46,
        "target_j5": target,
        "target_j5_complex_singlets": 226,
        "target_j5_real_rows": 452,
        "old_correction_k5_channels": source5["physical_total"],
        "new_correction_k6_channels": source6["physical_total"],
        "correction_channels_k0_to6_total": sum(
            row["physical_total"] for row in pre["theta12_source_by_radical_degree"][:7]
        ),
        "target_complex_singlets_j0_to5_total": sum(
            row["W320_singlets"] for row in pre["theta11_target_by_radical_degree"][:6]
        ),
        "source_guided_support": {
            "momentum_defect_j5": "Only theta10 leading radical degree k5 contributes because the exact CΓp action preserves radical degree.",
            "correction_j5": "Only theta12 source radical degrees k5 and k6 contribute because projected ordinary D maps k to k or k-1.",
            "prior_corrections": "Any change in k0..5 coefficients must preserve the earlier j0..4 equations; screening j5 in isolation is not sufficient.",
        },
        "bindings": {
            str(prepath.relative_to(ROOT)): digest(prepath),
            str(gatepath.relative_to(ROOT)): digest(gatepath),
            str(scalarpath.relative_to(ROOT)): digest(scalarpath),
        },
        "boundary": "Exact B4 character and radical support only. No j5 target Clebsch, correction image, first-lift membership, or scalar exclusion is claimed.",
    }
    out = BASE / "theta12_j5_preflight.json"
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(out.relative_to(ROOT)), "sha256": digest(out),
                      "target": target, "new_k6": source6["physical_total"]}))


if __name__ == "__main__":
    main()
