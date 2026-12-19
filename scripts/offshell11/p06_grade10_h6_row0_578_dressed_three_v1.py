#!/usr/bin/env python3
"""Direct full-PBW h6 row 0 to 578 on three dressed source channels."""

import hashlib
import json
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
from p06_grade14_h4_three_source_target_rank import load
from p06_grade20_q3_h3_selector_span import exterior_transform


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade10-h6-row0-578-dressed-three-v1.json"
NUMERATOR = [
    BASE / "actual-image-curvature-fourform-grade14-q3-20100-copy1-common-h4-forward-numerator.bin",
    BASE / "actual-image-curvature-fourform-grade14-q3-20100-copy3-common-h4-forward-numerator.bin",
]
SPLIT = BASE / "actual-image-curvature-fourform-grade18-q3-20100-common-h2-split.bin"
JETS14 = BASE / "actual-image-curvature-fourform-grade14-q3-h4-filtered-jets.json"
JETS18 = BASE / "actual-image-curvature-fourform-grade18-hook-common-parameter-jets.json"
TARGET14 = BASE / "actual-image-curvature-fourform-grade14-h4-three-source-target-rank.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    jets14 = json.loads(JETS14.read_text())
    jets18 = json.loads(JETS18.read_text())
    target14 = json.loads(TARGET14.read_text())
    assert jets14["passed"] and jets18["passed"] and target14["passed"]
    copies = {entry["copy"]: entry for entry in jets14["entries"]}
    assert set((1, 3)) <= set(copies)
    unit = []
    paths = [JETS14, JETS18, TARGET14, SPLIT, fock.PBW, fock.GAMMA]
    for copy, path in zip((1, 3), NUMERATOR):
        entry = next(e for e in target14["source_columns"]
                     if e["name"] == f"q3-theta20-20100-copy{copy}")
        assert sha(path) == entry["forward_numerator_sha256"]
        numerator = load(path, b"P06F14O1")
        assert all(value % 64 == 0 for value in numerator.values())
        unit.append({mask: value // 64 for mask, value in numerator.items()})
        paths.append(path)
    hook = next(entry for entry in jets18["entries"] if entry["label"] == "q3-20100")
    block = next(entry for entry in hook["blocks"] if entry["height"] == 2)
    assert sha(SPLIT) == block["split_payload_sha256"]
    split = load(SPLIT, b"P06H18J1")
    gb = fock.GAMMA.read_bytes()
    assert gb[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gb, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    forward = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    unit.append(exterior_transform(split, forward, 16))
    assert len(unit) == 3
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    inverse = {state: i for i, state in enumerate(states)}
    target = 578
    values = []
    for source in unit:
        after = fock.source_action(32768, fock.terms(sorted(source.items())))
        value = 0
        for intermediate, coefficient in after.items():
            row = inverse[intermediate]
            for j in range(sizes[row]):
                column = starts[row] + j
                if states[column] != target:
                    continue
                raw = matrix[offsets[row] + j]
                assert raw % 256 == 0
                factor = raw // 256 + (660 if row == column else 0)
                value -= coefficient * factor  # right Q maps input 0 to -|32768>
        values.append(value)
    receipt = {
        "schema": "p06-grade10-h6-row0-578-dressed-three-v1",
        "passed": True,
        "literal_row": [0, target],
        "source_indices": [22, 23, 32],
        "raw_target_values": values,
        "unit_source_supports": [len(source) for source in unit],
        "method": "Archived grade14 q3 h4 and grade18 q3 h2 filtered split jets are transported forward to unit sources, followed by direct right-Q input0 and complete unfiltered PBW Fhat reverse on output578.",
        "scope": "Three dressed source values on one literal h6 row. Four primitive q3 values are separate. Same-row h5 ambient correction is independently zero; corrected22 source projection and selector reduction are separate.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
    }
    OUT.write_text(json.dumps(receipt, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT, sha(OUT), values)


if __name__ == "__main__":
    main()
