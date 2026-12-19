#!/usr/bin/env python3
"""Independent six-permutation N3 raw-weight replay on h10 row1 to3."""

import hashlib
import json
import sys
from pathlib import Path

sys.argv = [sys.argv[0], "first"]
import p06_grade10_h10_n3_row1_3_replay_engine_v1 as replay

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRODUCER = BASE / "actual-image-curvature-fourform-grade10-h10-h9-n3-row1-3-screen-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h10-h9-n3-row1-3-independent-audit-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    primary = json.loads(PRODUCER.read_text())
    assert primary["passed"] and primary["all_sectors_zero"]
    replay.PRODUCER = BASE / "__no_producer_for_wrapper__.json"
    replay.OUT = OUT
    replay.ROWS = {"first": (1, 3, None, 0)}
    replay.main()
    receipt = json.loads(OUT.read_text())
    assert receipt["passed"]
    counts = [row["raw_target_weight_columns"] for row in receipt["entries"]]
    assert counts == [1197, 2447, 2447, 4791, 13602]
    assert counts == [row["raw_target_weight_columns"] for row in primary["entries"]]
    receipt["schema"] = "p06-grade10-h10-h9-n3-row1-3-independent-audit-v1"
    receipt["scope"] = "Separate six-permutation W3, physical44, U_phys and right-Morita replay of literal full-PBW row1 to3 with exact diagonal580. All24,484 raw type768 N3 target-weight columns vanish. Other h9 correction grades and selector compatibility remain open."
    receipt["input_sha256"][str(PRODUCER.relative_to(ROOT))] = sha(PRODUCER)
    receipt["input_sha256"][str(Path(replay.__file__).relative_to(ROOT))] = sha(Path(replay.__file__))
    OUT.write_text(json.dumps(receipt, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
