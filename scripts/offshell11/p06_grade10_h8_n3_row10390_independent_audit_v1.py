#!/usr/bin/env python3
"""Separate six-permutation full N3 replay on g10 h8 row 5864 to 10390."""

import hashlib
import json
import sys
from pathlib import Path

sys.argv = [sys.argv[0], "first"]
import p06_grade14_h4_n3_weight_rows_independent_audit as replay


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRODUCER = BASE / "actual-image-curvature-fourform-grade10-h8-n3-row5864-10390-preflight-v1.json"
CONTROLS = BASE / "actual-image-curvature-fourform-grade10-h8-new-row-unrestricted-controls-independent-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h8-n3-row5864-10390-independent-audit-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    assert json.loads(PRODUCER.read_text())["passed"]
    assert json.loads(CONTROLS.read_text())["passed"]
    replay.PRODUCER = PRODUCER
    replay.OUT = OUT
    replay.ROWS = {"first": (5864, 10390, 33385, -1)}
    replay.main()
    receipt = json.loads(OUT.read_text())
    assert receipt["passed"]
    assert [row["raw_target_weight_columns"] for row in receipt["entries"]] == [1197,2447,2447,4791,13602]
    receipt["schema"] = "p06-grade10-h8-n3-row5864-10390-independent-audit-v1"
    receipt["scope"] = "Separate six-permutation W3, physical44, U_phys and right-Morita replay of the exact g10 h8 literal row5864 to10390. All24,484 raw type768 weight columns vanish, while unrestricted direct W3 positive/mutation controls are independently sealed. This covers s²N3 on this row only, not N7/N5/N1 or the selector."
    receipt["input_sha256"][str(CONTROLS.relative_to(ROOT))] = sha(CONTROLS)
    receipt["input_sha256"][str(Path(replay.__file__).relative_to(ROOT))] = sha(Path(replay.__file__))
    OUT.write_text(json.dumps(receipt, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
