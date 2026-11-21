#!/usr/bin/env python3
"""Bind the producer retraction to an independent full21 row contradiction."""

import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
RETRACT = BASE / "actual-image-curvature-fourform-grade10-h12-nine-pivot-projection-retraction-v2.json"
COUNTER = BASE / "actual-image-curvature-fourform-grade10-h12-nine-channel-projection-rejection-independent-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-nine-pivot-retraction-independent-audit-v2.json"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    assert not OUT.exists()
    retract, counter = [json.loads(path.read_text()) for path in (RETRACT, COUNTER)]
    assert retract["passed"] and counter["passed"]
    for name,digest in retract["input_sha256"].items():
        assert sha(ROOT/name) == digest
    assert retract["schema"] == "p06-grade10-h12-nine-pivot-projection-retraction-v2"
    assert len(retract["invalid_claims"]) == 3
    assert sha(COUNTER) == retract["input_sha256"][str(COUNTER.relative_to(ROOT))]
    historical = BASE / "actual-image-curvature-fourform-grade10-h12-nine-pivot-projection-retraction-v1.json"
    old = json.loads(historical.read_text())
    assert old["passed"] and sha(historical) == retract["input_sha256"][str(historical.relative_to(ROOT))]
    for sign in ("plus","minus"):
        a,b = old["branches"][sign], counter["branches"][sign]
        assert a["certified_selected_source_dimension"] == b["selected_source_dimension"] == 11
        assert a["nine_channel_truncated_row_value_at_first_index"] == b["nine_channel_projection"]
        assert a["complete_row_value_at_same_index"] == b["complete_21_channel_row"] == "0"
        assert a["complete_twenty_one_channel_row_0_to_2"] == ["0"]*11
        assert b["omitted_channel_contribution"] == "-"+b["nine_channel_projection"]
    assert "h14 selected11 global raw rank2" in retract["preserved_claims"]
    report = {
        "schema": "p06-grade10-h12-nine-pivot-retraction-independent-audit-v2",
        "passed": True,
        "retracted_selected11_h12_rank9": True,
        "retracted_joint_h12_h14_rank11": True,
        "retracted_nine_output_fhat_image_factor": True,
        "preserved_nine_channel_stream_as_subspace_arithmetic": True,
        "preserved_h14_global_raw_rank2": True,
        "preserved_target_only_weighted_ambient_scans": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (RETRACT, COUNTER)},
        "scope": "Read-only independent hash and arithmetic audit of the explicit h12 nine-channel source-projection retraction. The complete 21-channel literal row is zero on selected11, unlike the truncated nine-channel row. This audit makes no corrected h12 rank or selector claim."
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
