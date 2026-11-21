#!/usr/bin/env python3
"""Independent full N5 raw-weight replay on h12 charge-one row0 to2."""

import hashlib
import json
import sys
from pathlib import Path

sys.argv = [sys.argv[0], "first"]
import p06_grade10_h6_n5_full_independent_audit as replay

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = BASE / "actual-image-curvature-fourform-grade10-h12-h11-n5-row0-2-screen-v1.json"
CONTROLS = BASE / "actual-image-curvature-fourform-grade10-h12-h11-lower-controls-independent-v1.json"
PRODUCER_ADAPTER = BASE / "actual-image-curvature-fourform-grade10-h12-h11-n5-producer-binding-v1.json"
CONTROL_ADAPTER = BASE / "actual-image-curvature-fourform-grade10-h12-h11-n5-control-binding-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-h11-n5-row0-2-independent-audit-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not any(path.exists() for path in (PRODUCER_ADAPTER, CONTROL_ADAPTER, OUT))
    primary, controls = json.loads(PRIMARY.read_text()), json.loads(CONTROLS.read_text())
    assert primary["passed"] and primary["all_sectors_zero"]
    assert primary["unit_input_output"] == [0, 2]
    assert controls["passed"]
    control = next(item for item in controls["controls"] if len(item["radical_word"]) == 5)
    assert control["exact_unrestricted_row"] == ["-165", "0"]
    PRODUCER_ADAPTER.write_text(json.dumps({
        "schema": "p06-grade10-h12-h11-n5-producer-binding-v1", "passed": True,
        "full_raw_target_weight_basis_zero": True,
        "selected_rows": [[0, 2]],
        "entries": [{"sector": item["sector"],
                     "target_weight_columns_scanned_until_first_hit": item["raw_target_weight_columns"],
                     "first_nonzero_raw_weight_basis": None}
                    for item in primary["entries"]],
        "input_sha256": {str(PRIMARY.relative_to(ROOT)): sha(PRIMARY)},
    }, sort_keys=True, separators=(",", ":")) + "\n")
    CONTROL_ADAPTER.write_text(json.dumps({
        "schema": "p06-grade10-h12-h11-n5-control-binding-v1", "passed": True,
        "entries": [{"literal_row": [0, 2],
                     "exact_unrestricted_row": control["exact_unrestricted_row"]}],
        "input_sha256": {str(CONTROLS.relative_to(ROOT)): sha(CONTROLS)},
    }, sort_keys=True, separators=(",", ":")) + "\n")
    replay.PRODUCER = PRODUCER_ADAPTER
    replay.CONTROLS = CONTROL_ADAPTER
    replay.OUT = OUT
    replay.ROWS = {"first": (0, 2, None, 0)}
    replay.main()
    receipt = json.loads(OUT.read_text())
    assert receipt["passed"]
    assert [item["raw_target_weight_columns"] for item in receipt["entries"]] == [9560, 18681, 18681, 35808, 103949]
    receipt["schema"] = "p06-grade10-h12-h11-n5-row0-2-independent-audit-v1"
    receipt["scope"] = "Separate exact W5 recurrence, physical44, U_phys and right-Morita replay of all186,679 raw type768 N5 target-weight columns on literal full-PBW row0 to2. Direct W5 unrestricted control is bound. N7/N9/N11 and selector compatibility remain open."
    receipt["input_sha256"][str(PRIMARY.relative_to(ROOT))] = sha(PRIMARY)
    receipt["input_sha256"][str(CONTROLS.relative_to(ROOT))] = sha(CONTROLS)
    receipt["input_sha256"][str(Path(replay.__file__).relative_to(ROOT))] = sha(Path(replay.__file__))
    OUT.write_text(json.dumps(receipt, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
