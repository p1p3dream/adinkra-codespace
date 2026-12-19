#!/usr/bin/env python3
"""Independent full N5 raw-weight replay on h10 row1 to3."""

import hashlib
import json
import sys
from pathlib import Path

sys.argv = [sys.argv[0], "first"]
import p06_grade10_h10_n5_row1_3_replay_engine_v1 as replay

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = BASE / "actual-image-curvature-fourform-grade10-h10-h9-n5-row1-3-screen-v1.json"
PRODUCER_ADAPTER = BASE / "actual-image-curvature-fourform-grade10-h10-h9-n5-row1-3-producer-binding-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h10-h9-n5-row1-3-independent-audit-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not any(path.exists() for path in (PRODUCER_ADAPTER, OUT))
    primary = json.loads(PRIMARY.read_text())
    assert primary["passed"] and primary["all_sectors_zero"]
    assert primary["unit_input_output"] == [1, 3]
    PRODUCER_ADAPTER.write_text(json.dumps({
        "schema": "p06-grade10-h10-h9-n5-producer-binding-v1", "passed": True,
        "full_raw_target_weight_basis_zero": True,
        "selected_rows": [[1, 3]],
        "entries": [{"sector": item["sector"],
                     "target_weight_columns_scanned_until_first_hit": item["raw_target_weight_columns"],
                     "first_nonzero_raw_weight_basis": None}
                    for item in primary["entries"]],
        "input_sha256": {str(PRIMARY.relative_to(ROOT)): sha(PRIMARY)},
    }, sort_keys=True, separators=(",", ":")) + "\n")
    replay.PRODUCER = PRODUCER_ADAPTER
    replay.OUT = OUT
    replay.ROWS = {"first": (1, 3, None, 0)}
    replay.main()
    receipt = json.loads(OUT.read_text())
    assert receipt["passed"]
    assert [item["raw_target_weight_columns"] for item in receipt["entries"]] == [9560, 18681, 18681, 35808, 103949]
    receipt["schema"] = "p06-grade10-h10-h9-n5-row1-3-independent-audit-v1"
    receipt["scope"] = "Separate exact W5 recurrence, physical44, U_phys and right-Morita replay of all186,679 raw type768 N5 target-weight columns on literal full-PBW row1 to3 with PBW diagonal580. An unrestricted positive control is separate and still pending; N7/N9 and selector compatibility remain open."
    receipt["input_sha256"][str(PRIMARY.relative_to(ROOT))] = sha(PRIMARY)
    receipt["input_sha256"][str(Path(replay.__file__).relative_to(ROOT))] = sha(Path(replay.__file__))
    OUT.write_text(json.dumps(receipt, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
