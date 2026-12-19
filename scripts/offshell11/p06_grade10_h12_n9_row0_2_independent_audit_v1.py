#!/usr/bin/env python3
"""Independent full N9 raw-weight replay of h12 charge-one row0 to2."""

import hashlib
import json
import sys
from pathlib import Path

sys.argv = [sys.argv[0], "seventh"]
import p06_grade14_h10_n9_weight_rows_independent_audit as replay

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = BASE / "actual-image-curvature-fourform-grade10-h12-h11-n9-row0-2-screen-v1.json"
ADAPTER = BASE / "actual-image-curvature-fourform-grade10-h12-h11-n9-producer-binding-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-h11-n9-row0-2-independent-audit-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not ADAPTER.exists() and not OUT.exists()
    primary = json.loads(PRIMARY.read_text())
    assert primary["passed"] and primary["all_sectors_zero"]
    assert primary["unit_input_output"] == [0, 2]
    ADAPTER.write_text(json.dumps({
        "schema": "p06-grade10-h12-h11-n9-producer-binding-v1", "passed": True,
        "selected_rows": [[0, 2]],
        "entries": [{"sector": item["sector"],
                     "target_weight_columns_scanned_until_first_hit": item["raw_target_weight_columns"],
                     "first_nonzero_raw_weight_basis": None}
                    for item in primary["entries"]],
        "input_sha256": {str(PRIMARY.relative_to(ROOT)): sha(PRIMARY)},
    }, sort_keys=True, separators=(",", ":")) + "\n")
    replay.PRODUCER = ADAPTER
    replay.OUT = OUT
    replay.ROW_KEY = "first"
    replay.ROWS = {"first": (0, 2, None, 0)}
    replay.main()
    receipt = json.loads(OUT.read_text())
    assert receipt["passed"]
    assert [item["raw_target_weight_columns"] for item in receipt["entries"]] == [24770, 47835, 47835, 91077, 266226]
    receipt["schema"] = "p06-grade10-h12-h11-n9-row0-2-independent-audit-v1"
    receipt["scope"] = "Separate exact Chevalley W9, physical44, U_phys and Morita replay of all477,743 raw type768 N9 target-weight columns on literal full-PBW row0 to2. Direct W9 unrestricted control is independently sealed. This row is one necessary h11 correction screen, not a selector theorem."
    receipt["input_sha256"][str(PRIMARY.relative_to(ROOT))] = sha(PRIMARY)
    receipt["input_sha256"][str(Path(replay.__file__).relative_to(ROOT))] = sha(Path(replay.__file__))
    OUT.write_text(json.dumps(receipt, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
