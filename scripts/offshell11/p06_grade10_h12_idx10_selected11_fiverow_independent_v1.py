#!/usr/bin/env python3
"""Audit one h12 all-charge source and five selected11 raw rows."""

import hashlib
import json
import struct
from fractions import Fraction
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade10_h14_idx4_allcharge_stream_independent_v1 import reverse_pbw
from p06_grade10_selected11_height_quotient_independent_v1 import rank, nullspace, dot


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
STREAM = BASE / "actual-image-curvature-fourform-grade10-h12-idx10-full-output-stream-v1.json"
UNIT = BASE / "actual-image-curvature-fourform-grade10-h12-idx10-unit-v1.bin"
BASIS = BASE / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json"
IMAGE = BASE / "actual-image-curvature-fourform-grade10-selected11-image-quotient-preflight-v1.json"
ROWS = [("h14", 0, 296), ("h14", 2452, 5259),
        ("h12", 1, 3), ("h12", 0, 33641), ("h12", 0, 872)]
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-idx10-selected11-fiverow-independent-v1.json"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    assert not OUT.exists()
    stream = json.loads(STREAM.read_text())
    basis, image = json.loads(BASIS.read_text()), json.loads(IMAGE.read_text())
    assert stream["passed"] and basis["passed"] and image["passed"]
    assert stream["source_index"] == 10 and stream["unit_support"] == 471120
    assert sha(UNIT) == stream["unit_payload_sha256"]
    assert [item["all_output_nonzero"] for item in stream["entries"]] == [72, 91, 252, 148]
    assert sum(item["absolute_charge_histogram"].get("1", 0) for item in stream["entries"]) > 0

    # Direct one-generator Chevalley action, independent of the producer's
    # compiled ann/cre/parity evaluator, on three complete reverse PBW rows.
    right = right_q.right_charge_input(0)
    assert right == {32768: -1}
    pbw = fock.load_pbw()
    targets = (2, 32771, 33641)
    reverse = {output: reverse_pbw(output, pbw) for output in targets}
    assert all(reverse[output] == [(output, 660)] for output in targets)
    blob = UNIT.read_bytes()
    assert blob[:8] == b"P06F14O1"
    count = struct.unpack_from("<I", blob, 8)[0]
    assert count == 471120 and len(blob) == 12 + 12 * count
    intermediate = {output: 0 for output in targets}
    hits = {output: 0 for output in targets}
    mutation = None
    for index in range(count):
        mask, value = struct.unpack_from("<Iq", blob, 12 + 12 * index)
        coefficient, output = fock.direct_term_action(mask, 32768)
        if coefficient and output in intermediate:
            intermediate[output] -= value * coefficient
            hits[output] += 1
            if mutation is None:
                mutation = (output, -660 * coefficient)
    expected = {2: -430848000, 32771: 35481600, 33641: 25945920}
    assert {output: 660 * value for output, value in intermediate.items()} == expected
    assert mutation and all(hits.values())
    for output, value in expected.items():
        assert [output, value] in stream["entries"][0]["largest_output_cells"]

    row_paths = [BASE / f"actual-image-curvature-fourform-grade10-{height}-full{17 if height == 'h14' else 21}-row{source}-{target}-dual-v1.json"
                 for height, source, target in ROWS]
    receipts = [json.loads(path.read_text()) for path in row_paths]
    assert all(item["passed"] for item in receipts)
    for output, value in expected.items():
        path = BASE / f"actual-image-curvature-fourform-grade10-h12-full21-row0-{output}-dual-independent-v1.json"
        if path.exists():
            row = json.loads(path.read_text())
            assert next(item["raw_row_value"] for item in row["source_rows"] if item["index"] == 10) == value
    branches = {}
    for sign in ("plus", "minus"):
        vectors = [[Fraction(x) for x in row] for row in basis["branches"][sign]["remaining_full38_source_basis"]]
        witness = [[Fraction(x) for x in row] for row in image["branches"][sign]["image_witness_rows_on_selected11"]]
        projected = [[dot([Fraction(x) for x in receipt["full38_raw_target_row"]], vector)
                      for vector in vectors] for receipt in receipts]
        assert rank(projected, 11) == 5
        kernel = nullspace(projected, 11)
        assert len(kernel) == 6
        image_rank = rank([[dot(row, vector) for vector in kernel] for row in witness], 6)
        assert image_rank == 3
        branches[sign] = {"joint_raw_rank": 5, "raw_kernel_dimension": 6,
                          "nonnull_fhat_rank_on_joint_raw_kernel": image_rank}
    report = {
        "schema": "p06-grade10-h12-idx10-selected11-fiverow-independent-v1",
        "passed": True,
        "source_index": 10,
        "unit_support": count,
        "all_charge_output_counts": [item["all_output_nonzero"] for item in stream["entries"]],
        "direct_chevalley_input0_cells": {str(output): {"full_output": expected[output],
                                                  "intermediate": intermediate[output],
                                                  "source_word_hits": hits[output]}
                                         for output in targets},
        "one_record_plus_one_mutation": list(mutation),
        "selected11_rows": [[height, source, target] for height, source, target in ROWS],
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                          (STREAM, UNIT, BASIS, IMAGE, *row_paths, fock.PBW)},
        "scope": "Independent direct-Chevalley source index10 canaries on three all-charge h12 cells, plus exact rational five-producer-row projection on selected11. The five raw rows rank5 but leave normalized-nonnull Fhat witness rank3 on a 6D raw kernel. Only source index10 cells are independently physical; other source coefficients are producer-bound. Ambient corrections, all-height selector and null momentum remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
