#!/usr/bin/env python3
"""Direct-action control on a selected11 h14 raw-row rank witness."""

import hashlib
import json
import struct
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade10_h14_idx4_allcharge_stream_independent_v1 import reverse_pbw


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
UNIT = BASE / "actual-image-curvature-fourform-grade10-h14-idx4-factorized-unit-v1.bin"
STREAM = BASE / "actual-image-curvature-fourform-grade10-h14-idx4-factorized-full-output-v1.json"
RAW = [BASE / f"actual-image-curvature-fourform-grade10-h14-full17-row{a}-{b}-dual-v1.json"
       for a, b in ((0, 296), (2452, 5259))]
ROWSPAN = BASE / "actual-image-curvature-fourform-grade10-h14-selected11-raw-rowspan-independent-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h14-selected11-row-canaries-independent-v1.json"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    assert not OUT.exists()
    stream, rows, span = json.loads(STREAM.read_text()), [json.loads(p.read_text()) for p in RAW], json.loads(ROWSPAN.read_text())
    assert stream["passed"] and span["passed"] and all(item["passed"] for item in rows)
    cells = [(0, 296, 648806400), (2452, 5259, 1946419200)]
    for (input_state, output_state, value), receipt in zip(cells, rows):
        assert receipt["full38_raw_target_row"][4] == value
        entry = next(item for item in stream["entries"] if item["input"] == input_state)
        assert [output_state, value] in entry["largest_output_cells"]
    assert all(branch["raw_pivot_rows"] == [[0, 296], [2452, 5259]] and
               branch["nonnull_fhat_rank_on_raw_kernel"] == 3
               for branch in span["branches"].values())

    right = right_q.right_charge_input(0)
    assert right == {32768: -1}
    reverse = reverse_pbw(296, fock.load_pbw())
    assert reverse == [(296, 660)]
    blob = UNIT.read_bytes()
    count = struct.unpack_from("<I", blob, 8)[0]
    assert count == 1363248
    before = 0
    hits = 0
    mutation_delta = None
    for i in range(count):
        mask, coefficient = struct.unpack_from("<Iq", blob, 12 + 12 * i)
        term, output = fock.direct_term_action(mask, 32768)
        if term and output == 296:
            before -= coefficient * term
            hits += 1
            if mutation_delta is None:
                mutation_delta = -660 * term
    assert before == 983040
    assert before * 660 == 648806400
    assert hits and mutation_delta
    report = {
        "schema": "p06-grade10-h14-selected11-row-canaries-independent-v1",
        "passed": True,
        "raw_rank_two_rows": [list(cell[:2]) for cell in cells],
        "unit_index4_values": [cell[2] for cell in cells],
        "direct_chevalley_row0_296": {"right_q": sorted(right.items()),
                                      "reverse_pbw": reverse,
                                      "after_t_value": before,
                                      "source_word_hits": hits,
                                      "full_output": before * 660,
                                      "one_record_plus_one_mutation_delta": mutation_delta},
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                          (UNIT, STREAM, ROWSPAN, *RAW, fock.PBW)},
        "scope": "One source index4 direct Chevalley canary on raw selected11 h14 rank-witness row0→296 and stream-to-raw comparisons on row2452→5259. Other16 source columns are producer-bound only; ambient corrections and selector rank remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
