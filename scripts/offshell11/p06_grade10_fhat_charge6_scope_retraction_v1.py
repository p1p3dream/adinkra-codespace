#!/usr/bin/env python3
"""Fail-closed scope correction for the grade-ten nonnull image claim."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
CUDA = ROOT / "cuda/p06_curvature_fourform_longitudinal_membership_grade10_v1.cu"
GPU = P06 / "actual-image-curvature-fourform-grade10-full38-stream-independent-audit-v2.json"
PRODUCER = P06 / "actual-image-curvature-fourform-grade10-selected11-all-image-factors-final-binder-v1.json"
INDEPENDENT = P06 / "actual-image-curvature-fourform-grade10-selected11-all-image-factors-final-independent-v1.json"
OLD_NOTE = P06 / "actual-image-curvature-fourform-grade10-complete-ambient-nonnull-image-exclusion-20261101.md"
OUT = P06 / "actual-image-curvature-fourform-grade10-fhat-charge6-scope-retraction-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    code = CUDA.read_text()
    assert "if(abs(charge(states[col]))==6)" in code
    gpu = json.loads(GPU.read_text())
    producer = json.loads(PRODUCER.read_text())
    independent = json.loads(INDEPENDENT.read_text())
    assert gpu["passed"] and producer["passed"] and independent["passed"]
    assert all(gpu["branches"][sign]["nonnull_longitudinal120_image_rank"] == 3
               for sign in ("plus", "minus"))
    assert all(producer["branches"][sign]["nonnull_fhat_image_rank_after_all_three_factors"] == 0
               for sign in ("plus", "minus"))
    report = {"schema": "p06-grade10-fhat-charge6-scope-retraction-v1",
              "passed": True, "superseded_claim": "Complete normalized-nonnull Fhat image zero and nonzero-image exclusion for homogeneous grade10 strict regular-G4 common A' family",
              "established_scope": "Three correction-clean selected selector factors have rank3 on selected11 and cut its source dimension to8. They annihilate the certified |charge|=6 longitudinal120 Fhat projection. Full all-charge Fhat image on selected8 is not established.",
              "reason": "GPU source rank uses image() with an explicit abs(output charge)==6 guard. The independent all-row receipt labels its result nonnull_longitudinal120_image_rank, not full Fhat rank. No full-output completeness bridge is bound by either final grade10 binder.",
              "corrected_status": "grade10 homogeneous nonzero-image exclusion open pending complete all-charge Fhat on the selected8 kernel or a representation-theoretic completeness proof",
              "unaffected": "Complete38 source provenance, C_sigma rank3/kernel35, all literal correction-clean selector rows, their selected11→8 source rank and all ambient zero scans remain valid in their established scopes.",
              "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                               for path in (CUDA, GPU, PRODUCER, INDEPENDENT, OLD_NOTE)}}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
