#!/usr/bin/env python3
"""Independent full-Fock rank replay for the four geometric h8 maps."""
from __future__ import annotations

import hashlib
import json
import random
import struct
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
from p06_grade14_h4_three_source_independent_audit import right_charge, word_action
from p06_grade14_h6_three_row_necessary_independent_audit import rank

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = BASE / "actual-image-curvature-fourform-grade14-h8-four-geometric-global-rank.json"
OUT = BASE / "actual-image-curvature-fourform-grade14-h8-four-geometric-global-independent-audit.json"
NAMES = ("q1-theta16-00100", "q3-theta20-00100", "q5-theta24-00100", "q7-theta28-00100")
SCALES = (256, 64, 16, 4)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    blob = path.read_bytes()
    assert blob[:8] == b"P06F14O1"
    n = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * n
    return dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(n))


def main():
    primary = json.loads(PRIMARY.read_text())
    assert primary["passed"]
    pbw = fock.load_pbw()
    states, starts, sizes, offsets, matrix = pbw
    inverse = {state: i for i, state in enumerate(states)}
    assert len(inverse) == 65536
    rows = defaultdict(lambda: [0] * 4)
    source_info = []
    rng = random.Random(1408)
    for col, (name, scale) in enumerate(zip(NAMES, SCALES)):
        path = BASE / f"actual-image-curvature-fourform-grade14-{name}-h8-forward-numerator.bin"
        records = read(path)
        assert all(value % scale == 0 for value in records.values())
        unit = {mask: value // scale for mask, value in records.items()}
        prepared = fock.terms(sorted(unit.items()))
        for _ in range(32):
            mask, coeff = rng.choice(list(unit.items()))
            state = rng.randrange(65536)
            factor, target = word_action(mask, state)
            expected = {target: coeff * factor} if factor else {}
            assert fock.source_action(state, fock.terms([(mask, coeff)])) == expected
        nonzero_columns = 0
        for inp in range(65536):
            after = defaultdict(int)
            for state, charge in right_charge(inp).items():
                for out, value in fock.source_action(state, prepared).items():
                    after[out] += charge * value
            image = defaultdict(int)
            for intermediate, coefficient in after.items():
                if not coefficient:
                    continue
                index = inverse[intermediate]
                for j in range(sizes[index]):
                    pos = starts[index] + j
                    target = states[pos]
                    if abs(fock.charge(target)) != 6:
                        continue
                    raw = matrix[offsets[index] + j]
                    assert raw % 256 == 0
                    factor = raw // 256 + (660 if index == pos else 0)
                    if factor:
                        image[target] += coefficient * factor
            image = {target: value for target, value in image.items() if value}
            nonzero_columns += bool(image)
            for target, value in image.items():
                rows[(inp, target)][col] = value
        source_info.append({"name": name, "unit_terms": len(unit),
                            "nonzero_input_columns": nonzero_columns,
                            "numerator_sha256": sha(path)})
        print(name, len(unit), nonzero_columns, len(rows), flush=True)
    compact = [value for value in rows.values() if any(value)]
    assert rank(compact) == primary["global_raw_target_rank"] == 2
    assert len(rows) == primary["distinct_nonzero_target_cells"] == 1022
    for entry in primary["selected_independent_rows"]:
        assert rows[(entry["input"], entry["output"])] == entry["values"]
    assert source_info == primary["sources"]
    selected_three = [{"input": inp, "output": out, "values": rows[(inp, out)]}
                      for inp, out in ((2452, 1641), (5737, 5739), (54817, 26898))]
    report = {
        "schema": "p06-grade14-h8-four-geometric-global-independent-audit-v1",
        "passed": True,
        "all_unit_input_columns_per_source": 65536,
        "distinct_target_cells": len(rows),
        "exact_global_target_rank": rank(compact),
        "source_info": source_info,
        "selected_three_rows": selected_three,
        "literal_word_action_canaries": 32 * len(NAMES),
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (PRIMARY, fock.PBW, fock.GAMMA)},
        "scope": "Independent all-Fock-column raw target rank of four geometric first-h8 maps. The q1 extra source and h7 ambient correction are separate.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
