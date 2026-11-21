#!/usr/bin/env python3
"""Read-only exact sparse ABI and four-mode GPU check for grade-six q1."""

import hashlib
import json
import struct
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
RUN = P06 / "curvature-fourform-grade6-q1-canary-v1"
SOURCE = P06 / "actual-image-curvature-fourform-grade6-q1-theta8-00100-cyclic-canary-v1.json"
CUDA = ROOT / "cuda/p06_curvature_fourform_longitudinal_membership_grade10_allcharge_v2.cu"
OUT = P06 / "actual-image-curvature-fourform-grade6-q1-gpu-canary-binder-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    source = json.loads(SOURCE.read_text())
    assert source["passed"] and source["cyclic_terms"] == 728
    payload = ROOT / source["payload"]
    assert sha(payload) == source["payload_sha256"]
    reports = {mode: RUN / ("q1" + ("-"+mode if mode != "normal" else "") + ".json")
               for mode in ("normal", "replay", "memcheck", "synccheck")}
    original = reports["normal"].read_bytes()
    assert all(path.read_bytes() == original for path in reports.values())
    data = json.loads(original)
    assert data["passed"] and data["source_grade"] == 24
    assert data["target_weight"] == [2,2,2,0,0]
    assert data["matrix_cells"] == data["matrix_checks"] == 1639960
    assert data["max_block"] == 222
    assert all("ERROR SUMMARY: 0 errors" in
               (RUN / f"q1-{mode}.log").read_text()
               for mode in ("memcheck", "synccheck"))
    binary = (RUN / "q1.bin").read_bytes()
    assert binary[:8] == b"P06GAV1\0"
    cells, degree = struct.unpack_from("<II", binary, 8)
    assert cells == 1639960 and degree == 24
    position = 16
    counts = []
    maxima = []
    first = []
    for channel in range(4):
        count, = struct.unpack_from("<I", binary, position)
        position += 4
        previous = -1
        maximum = 0
        first_cell = None
        for _ in range(count):
            cell, value = struct.unpack_from("<Iq", binary, position)
            position += 12
            assert previous < cell < cells and value
            previous = cell
            if first_cell is None:
                first_cell = [cell, value]
            maximum = max(maximum, abs(value))
        counts.append(count)
        maxima.append(maximum)
        first.append(first_cell)
    assert position == len(binary)
    assert counts[0] == data["image_nonzero"]
    assert counts[1:] == data["membership_nonzero"]
    assert maxima[0] == data["image_max_abs"]
    assert maxima[1:] == data["membership_maximum"]
    assert first[0][0] == data["first_nonzero"]
    assert first[1][0] == data["membership_first_cell"][0]
    assert sha(RUN / "q1.bin") == "f6ad2cc4f7d6ec159754aa29cd3bac2ce252c532c732d0853059d288cc230ac1"
    inputs = [SOURCE, payload, CUDA, RUN / "q1.bin", *reports.values(),
              RUN / "q1-memcheck.log", RUN / "q1-synccheck.log"]
    report = {"schema": "p06-grade6-q1-gpu-canary-binder-v1", "passed": True,
              "source_grade": 24, "matrix_cells": cells,
              "sparse_nonzero": counts, "sparse_maximum": maxima,
              "first_sparse_cells": first,
              "four_mode_json_byte_equal": True,
              "remote_four_mode_binary_sha256": sha(RUN / "q1.bin"),
              "memcheck_and_synccheck_zero_errors": True,
              "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in inputs},
              "scope": "One-column all-charge GPU format/capacity canary and exact sparse ABI check for grade-six q1 at p=z. Its nonzero membership residual excludes this single source alone, not combinations with the other 55 channels. No full source rank, selector or irreducibility claim."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), counts)


if __name__ == "__main__":
    main()
