#!/usr/bin/env python3
"""Exact saved-matrix gate for B8 on the two q=+/-6 120 sectors."""

from __future__ import annotations

import hashlib
import json
import struct
import sys
from array import array
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PBW = ROOT / "results/primitive_scalar_pbw_v2/device.json.bin"
B8 = ROOT / "results/momentum_quartic_scalar_spectrum_v1/device.json.bin"
SPECTRUM = ROOT / "results/fock_little_group_scalar_spectrum_v2/device.json"
PBW_REPORT = ROOT / "results/primitive_scalar_pbw_v2/validation_report.json"
B8_REPORT = ROOT / "results/momentum_quartic_scalar_spectrum_v1/validation_report.json"
SPECTRUM_REPORT = ROOT / "results/fock_little_group_scalar_spectrum_v2/validation_report.json"
OUT = ROOT / "results/direct_splitting_scalar120_b8_null_filter_20261031/receipt.json"
N = 65536
CELLS = 3140062


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def charge(state: int) -> int:
    return -sum(1 if a.bit_count() % 2 == 0 else -1 for a in range(16)
                if state & (1 << a))


def main() -> None:
    reports = [json.loads(p.read_text()) for p in (PBW_REPORT, B8_REPORT, SPECTRUM_REPORT)]
    for report, payload in zip(reports, (PBW, B8, SPECTRUM)):
        assert report["passed"]
        field = "report_sha256" if payload.suffix == ".json" else "payload_sha256"
        assert next(s for s in report["stages"] if s["mode"] == "device")[field] == sha(payload)
    spectrum = json.loads(SPECTRUM.read_text())
    assert spectrum["passed"] and spectrum["bad"] == 0
    channels = sorted((c["q"], c["dimension"], c["multiplicity"],
                       c["doubled_D5_highest_weight"], c["B_trace_on_multiplicity_space"])
                      for c in spectrum["channels"] if abs(c["q"]) == 6)
    assert channels == [(-6, 120, 1, [2, 2, 2, 0, 0], 0),
                        (6, 120, 1, [2, 2, 2, 0, 0], 0)]
    b8_json = json.loads((B8.parent / "device.json").read_text())
    assert b8_json["passed"] and b8_json["charge_bad"] == 0
    assert b8_json["matrix_checks"] == CELLS
    with PBW.open("rb") as file:
        assert file.read(8) == b"OMEGAPB1"
        header = struct.unpack("<8I3Q", file.read(56))
        assert header[0:3] == (0, 0, 0) and header[8] == CELLS
        states = struct.unpack(f"<{N}I", file.read(4 * N))
        start = struct.unpack(f"<{N}I", file.read(4 * N))
        size = struct.unpack(f"<{N}I", file.read(4 * N))
        offset = struct.unpack(f"<{N}I", file.read(4 * N))
    assert sum(size) == CELLS
    assert all(start[i] <= N and start[i] + size[i] <= N and
               offset[i] + size[i] <= CELLS for i in range(N))
    rows = [i for i, state in enumerate(states) if abs(charge(state)) == 6]
    assert [sum(charge(states[i]) == q for i in rows) for q in (-6, 6)] == [120, 120]
    assert sys.byteorder == "little"
    with B8.open("rb") as file:
        assert file.read(8) == b"SCALP4B1"
        assert B8.stat().st_size == 120 + 8 * CELLS
        file.seek(120)
        matrix = array("q")
        matrix.fromfile(file, CELLS)
    assert matrix.itemsize == 8
    charges = [charge(state) for state in states]
    cells = sum(size[i] for i in rows)
    nonzero = sum(matrix[offset[i] + j] != 0 for i in rows for j in range(size[i]))
    column_nonzero = 0
    charge_bad = 0
    nonzero_total = 0
    for row in range(N):
        qr = charges[row]
        for j in range(size[row]):
            value = matrix[offset[row] + j]
            if value:
                nonzero_total += 1
                qc = charges[start[row] + j]
                charge_bad += qr != qc
                column_nonzero += abs(qc) == 6
    assert cells == 23360 and nonzero == 0 and column_nonzero == 0
    assert charge_bad == 0 and nonzero_total > 0
    # A one-entry mutation in a q=+/-6 row is detected by the same predicate.
    mutation_index = offset[rows[0]]
    assert matrix[mutation_index] == 0
    matrix[mutation_index] = 1
    mutated_nonzero = sum(matrix[offset[i] + j] != 0 for i in rows for j in range(size[i]))
    assert mutated_nonzero == 1
    matrix[mutation_index] = 0
    payload = {
        "passed": True,
        "scope": "B8 left-D action on both q=+/-6 Spin10 120 sectors at p^2=1; polynomial identity on Fhat image follows by covariance and density",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in
                         (PBW, B8, SPECTRUM, PBW_REPORT, B8_REPORT, SPECTRUM_REPORT)},
        "q6_channels": channels,
        "q_conservation_full_matrix_checks_from_saved_gpu_certificate": CELLS,
        "q6_rows": len(rows),
        "q6_matrix_cells_checked_exactly": cells,
        "q6_nonzero_B8_cells": nonzero,
        "q6_nonzero_B8_input_column_cells": column_nonzero,
        "full_matrix_nonzero_cells_scanned_for_charge": nonzero_total,
        "full_matrix_charge_violations": charge_bad,
        "one_entry_mutation_detected": mutated_nonzero != 0,
        "derived_polynomial_identities_on_Fhat_image": [
            "B8 Fhat = 0", "(q^2-36s) Fhat = 0"],
        "claim_limit": "Only the left-D scalar operator algebra generated by B8, q^2, s; not tensor equations, right/spectator operators, or a different carrier"
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(OUT)
    print("q6 rows", len(rows), "cells", cells, "nonzero", nonzero)


if __name__ == "__main__":
    main()
