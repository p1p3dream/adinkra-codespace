#!/usr/bin/env python3
"""Separate full N5 raw-weight replay on g10 h8 row 5864 to 10390."""

import hashlib
import json
import sys
from pathlib import Path

sys.argv = [sys.argv[0], "first"]
import p06_grade10_h6_n5_full_independent_audit as replay


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRODUCER = BASE / "actual-image-curvature-fourform-grade10-h8-n5-row5864-10390-indexed-v1.json"
CONTROLS = BASE / "actual-image-curvature-fourform-grade10-h8-new-row-unrestricted-controls-independent-v1.json"
CONTROL_ADAPTER = BASE / "actual-image-curvature-fourform-grade10-h8-n5-row10390-control-binding-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h8-n5-row5864-10390-independent-audit-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists() and not CONTROL_ADAPTER.exists()
    producer = json.loads(PRODUCER.read_text())
    controls = json.loads(CONTROLS.read_text())
    assert producer["passed"] and producer["full_raw_target_weight_basis_zero"]
    assert producer["selected_rows"] == [[5864, 10390]]
    assert controls["passed"]
    selected = next(x for x in controls["controls"]
                    if x["radical_degree"] == 5 and x["output"] == 10390)
    assert selected["value"] == ["1320", "0"]
    CONTROL_ADAPTER.write_text(json.dumps({
        "schema": "p06-grade10-h8-n5-row10390-control-binding-v1",
        "passed": True,
        "entries": [{"literal_row": [5864, 10390], "exact_unrestricted_row": selected["value"]}],
        "input_sha256": {str(CONTROLS.relative_to(ROOT)): sha(CONTROLS)},
        "scope": "Adapter binding the independently replayed direct W5 unrestricted control to the literal row used by the generic full raw-weight auditor. No raw-weight inference.",
    }, sort_keys=True, separators=(",", ":")) + "\n")
    replay.PRODUCER = PRODUCER
    replay.CONTROLS = CONTROL_ADAPTER
    replay.OUT = OUT
    replay.ROWS = {"first": (5864, 10390, 33385, -1)}
    replay.main()
    receipt = json.loads(OUT.read_text())
    assert receipt["passed"]
    assert [row["raw_target_weight_columns"] for row in receipt["entries"]] == [9560,18681,18681,35808,103949]
    receipt["schema"] = "p06-grade10-h8-n5-row5864-10390-independent-audit-v1"
    receipt["scope"] = "Separate exact W5 recurrence, physical44, U_phys and right-Morita replay on all186,679 raw type768 target-weight columns for g10 h8 row5864 to10390. The independently checked direct W5 unrestricted positive/mutation control is bound. This covers sN5 on this row only, not N7/N3/N1 or the selector."
    receipt["input_sha256"][str(CONTROLS.relative_to(ROOT))] = sha(CONTROLS)
    receipt["input_sha256"][str(Path(replay.__file__).relative_to(ROOT))] = sha(Path(replay.__file__))
    OUT.write_text(json.dumps(receipt, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
