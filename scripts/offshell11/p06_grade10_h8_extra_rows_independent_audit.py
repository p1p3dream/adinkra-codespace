#!/usr/bin/env python3
"""Independent archived unit-source replay of two additional grade10 h8 rows."""

import hashlib
import json
import struct
from pathlib import Path

from p06_grade14_h4_three_source_independent_audit import right_charge, word_action
from p06_grade14_h2_n1_weight_row_independent_audit import fhat_rows


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
OLD = P06 / "actual-image-curvature-fourform-grade14-h6-six-source-target-rank.json"
TWO = P06 / "actual-image-curvature-fourform-grade10-h8-two-row-correction-clean-gate-v1.json"
THIRD = P06 / "actual-image-curvature-fourform-grade10-h8-reused-grade14-row2452-target-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade10-h8-extra-rows-independent-audit-v1.json"
ROWS = [(27031, 5739), (2452, 1641)]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    old, two, third = [json.loads(path.read_text()) for path in (OLD, TWO, THIRD)]
    assert all(x["passed"] for x in (old, two, third))
    inverse = fhat_rows({output for _, output in ROWS})
    right = {inp: right_charge(inp) for inp, _ in ROWS}
    values = [[0] * 6 for _ in ROWS]
    for col, (entry, scale) in enumerate(zip(old["sources"], (128, 128, 128, 32, 8, 2))):
        path = P06 / f"actual-image-curvature-fourform-grade14-{entry['name']}-h6-forward-numerator.bin"
        assert sha(path) == entry["numerator_sha256"]
        blob = path.read_bytes()
        assert blob[:8] == b"P06F14O1"
        n, = struct.unpack_from("<I", blob, 8)
        assert n == entry["unit_terms"] and len(blob) == 12 + 12*n
        for j in range(n):
            mask, numerator = struct.unpack_from("<Iq", blob, 12 + 12*j)
            assert numerator % scale == 0
            coefficient = numerator // scale
            for row, (inp, output) in enumerate(ROWS):
                wanted = inverse[output]
                for state, rr in right[inp].items():
                    action, middle = word_action(mask, state)
                    if action:
                        values[row][col] += coefficient * rr * action * wanted.get(middle, 0)
        print(entry["name"], n, flush=True)
    dressed = [[row[1], -row[0] // 8, row[2], row[3], row[4], row[5]]
               for row in values]
    assert values[1] == third["grade14_six_source_values"]
    assert dressed[0] == two["dressed_two_by_six_target_matrix"][1]
    assert dressed[1] == third["grade10_six_dressed_source_values"]
    out = {
        "schema": "p06-grade10-h8-extra-rows-independent-audit-v1",
        "passed": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (OLD, TWO, THIRD)},
        "literal_rows": [list(x) for x in ROWS],
        "archived_grade14_values": values,
        "grade10_six_dressed_values": dressed,
        "scope": "Independent literal right-Q, Clifford word and PBW Fhat replay of row27031 and row2452 on all six normalized archived unit source streams. Exact q2 geometric=-8×copy2 mapping. Raw target only; h7 corrections and primitive h8 channels separate.",
    }
    assert not OUT.exists()
    OUT.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
