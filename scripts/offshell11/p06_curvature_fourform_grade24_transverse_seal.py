#!/usr/bin/env python3
"""Exact three-column transverse210 grade24 constrained-source screen."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
RUN = BASE / "curvature-fourform-grade24-transverse-stream-v1"
NAMES = ("q0-theta24", "q2-theta28-00010", "q2-theta28-10002")


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sparse(name: str):
    data = (RUN / f"{name}.bin").read_bytes()
    assert data[:8] == b"P06GAV1\0"
    cells, grade = struct.unpack_from("<II", data, 8)
    offset, channels = 16, []
    for _ in range(4):
        count = struct.unpack_from("<I", data, offset)[0]
        offset += 4
        values = {}
        for _ in range(count):
            cell, value = struct.unpack_from("<Iq", data, offset)
            offset += 12
            assert value and cell not in values
            values[cell] = value
        channels.append(values)
    assert offset == len(data) and cells == 1312584
    return grade, channels


columns = [sparse(name) for name in NAMES]
assert [grade for grade, _ in columns] == [8, 4, 4]
assert all(not row[1] and not row[2] for _, row in columns)
A, B, H = (rows for _, rows in columns)
assert len(A[3]) == len(B[3]) == 24128 and len(H[3]) == 46378
assert A[3].keys() == B[3].keys()
assert all(3 * A[3][cell] + 2 * B[3][cell] == 0 for cell in A[3])
assert [A[3][10607], B[3][10607], H[3][10607]] == [133120, -199680, -37440]
assert [A[3].get(11969, 0), B[3].get(11969, 0), H[3][11969]] == [0, 0, 58240]
assert H[3][11969] != 0
assert A[0].get(90876, 0) == -2196480 and B[0].get(90876, 0) == -126720
assert 3 * A[0][90876] + 2 * B[0][90876] == -6842880

preflight = json.loads((BASE / "actual-image-curvature-fourform-grade24-preflight.json").read_text())
hook = json.loads((BASE / "actual-image-curvature-fourform-grade24-10002-source.json").read_text())
sources = json.loads((BASE / "actual-image-curvature-fourform-grade24-transverse-sources.json").read_text())
prior = json.loads((BASE / "actual-image-curvature-fourform-grade26-transverse-join.json").read_text())
assert preflight["passed"] and preflight["total_hom_dimension"] == 6
assert hook["passed"] and hook["transverse210_D5_highest_nullity"] == 1
assert sources["passed"]
assert prior["all_even_degree_shift_cells"] == {"-6": 0, "-4": 0, "-2": 0, "0": 0, "2": 1312584, "4": 0, "6": 0}

inputs = [BASE / "actual-image-curvature-fourform-grade24-preflight.json",
          BASE / "actual-image-curvature-fourform-grade24-10002-source.json",
          BASE / "actual-image-curvature-fourform-grade24-transverse-sources.json",
          BASE / "actual-image-curvature-fourform-grade26-transverse-join.json",
          ROOT / "cuda/p06_curvature_fourform_longitudinal_membership_v1.cu",
          ROOT / "results/primitive_scalar_pbw_v2/device.json.bin",
          ROOT / "results/momentum_quartic_scalar_spectrum_v1/device.json.bin",
          BASE / "actual-image-curvature-fourform-grade24-q0-theta24.bin",
          BASE / "actual-image-curvature-fourform-grade24-q2-theta28-00010.bin",
          BASE / "actual-image-curvature-fourform-grade24-10002-transverse.bin",
          BASE / "actual-image-curvature-fourform-grade24-10002-mutant.bin"]
for name in NAMES:
    normal_path = RUN / f"{name}.json"
    normal = normal_path.read_bytes()
    report = json.loads(normal)
    assert report["passed"] and report["matrix_cells"] == report["matrix_checks"] == 1312584
    assert report["target_weight"] == [2, 2, 2, 2, 0]
    assert report["membership_nonzero"][:2] == [0, 0]
    inputs += [normal_path, RUN / f"{name}.bin"]
    for mode in ("replay", "memcheck", "synccheck"):
        report_path = RUN / f"{name}-{mode}.json"
        bin_path = RUN / f"{name}-{mode}.bin"
        assert report_path.read_bytes() == normal
        assert bin_path.read_bytes() == (RUN / f"{name}.bin").read_bytes()
        inputs += [report_path, bin_path]
        if mode in ("memcheck", "synccheck"):
            log = RUN / f"{name}-{mode}.log"
            assert "ERROR SUMMARY: 0 errors" in log.read_text()
            inputs.append(log)
mutation = sparse("q2-theta28-10002-mutation")[1]
assert H[0][94656] == 18480 and mutation[0][94656] == 17160
assert H[3][10860] == 159744 and mutation[3][10860] == 157248
inputs += [RUN / "q2-theta28-10002-mutation.json", RUN / "q2-theta28-10002-mutation.bin"]

seal = {
    "schema": "p06-curvature-fourform-grade24-transverse-join-v1",
    "passed": True,
    "complete_transverse_channels": ["q0 theta24 00010", "q2 theta28 00010 p²A", "q2 theta28 10002"],
    "transverse_residual_rank_each_branch": 2,
    "N_old_witness_rows": [{"cell": 10607, "values": [133120, -199680, -37440]},
                           {"cell": 11969, "values": [0, 0, 58240]}],
    "all_cell_identity": "3 N_old(q0)+2 N_old(q2 00010)=0 on all 24128 support cells and all zero cells; M_plus=M_minus=0 for every column",
    "constrained_transverse_kernel": [3, 2, 0],
    "Fhat_nonzero_kernel_witness": {"cell": 90876, "value": -6842880},
    "hook_10002_transverse_status": "The new 10002 coefficient is forced zero by a hook-only N_old row; it does not repair the transverse source residual at grade24.",
    "complete_weight_cells": 1312584,
    "all_even_degree_shift_cells": prior["all_even_degree_shift_cells"],
    "four_mode_byte_identical_json_and_sparse": True,
    "sanitizer_errors": 0,
    "mutation": {"input_mask": 65832, "coefficient_before_after": [-14, -13],
                 "Fhat_cell_94656_before_after": [18480, 17160],
                 "N_old_cell_10860_before_after": [159744, 157248]},
    "scope": "Exact generic-nonnull transverse Spin10 210 source span only. The full grade24 unrestricted four-form map still requires longitudinal120 q1/q2-second/q3 screening. No null physical84, polynomial global map, or off-shell chain map is claimed.",
    "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in inputs},
}
path = BASE / "actual-image-curvature-fourform-grade24-transverse-join.json"
path.write_text(json.dumps(seal, indent=2, sort_keys=True) + "\n")
print(sha(path))
