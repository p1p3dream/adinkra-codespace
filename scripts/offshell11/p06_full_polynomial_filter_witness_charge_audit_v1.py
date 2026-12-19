#!/usr/bin/env python3
"""Decode affected P06 witness cells and apply the full rank-120 charge filter."""

from __future__ import annotations

import bisect
import hashlib
import json
from pathlib import Path

import p06_grade24_h3_f1_probe as fock

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-full-polynomial-filter-witness-charge-audit-v1.json"
SOURCE = ROOT / "cuda/p06_curvature_fourform_longitudinal_membership_grade10_allcharge_v2.cu"
GRADE10 = P06 / "actual-image-curvature-fourform-grade10-full38-allcharge-selected8-rank-v2.json"
GRADE12 = P06 / "actual-image-curvature-fourform-grade12-h7-post-h9-two-row-full-output-necessary.json"
FILTER = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_fhat_unit_filter_audit_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def weight(state: int) -> list[int]:
    result = [0] * 5
    for a in range(16):
        if state >> a & 1:
            for b in range(5):
                result[b] += 1 if ((a >> (4 - b)) & 1) == 0 else -1
    return result


def key(degree: int, w: list[int]) -> int:
    out = degree
    for b, value in enumerate(w):
        assert -32 <= value <= 31
        out |= (value + 32) << (5 + 6 * b)
    return out


def main() -> None:
    assert not OUT.exists()
    source = SOURCE.read_text()
    assert "axis<(P06_LONGITUDINAL?3:4)?2:0" in source
    assert "value+=H[offset[row]+k]*(A[ao[mid]+j]+(mid==col?660:0));" in source
    grade10, grade12, filtered = (json.loads(path.read_text()) for path in
                                  (GRADE10, GRADE12, FILTER))
    assert grade10["passed"] and grade12["passed"] and filtered["passed"]
    witness = grade10["branches"]["plus"]["exact_witness_cell_indices"]
    assert witness == grade10["branches"]["minus"]["exact_witness_cell_indices"]
    assert witness == [0, 2, 3, 6, 7, 22, 38, 90]
    selected = witness + [866998, 866999]
    states, *_ = fock.load_pbw()
    keys = [key(state.bit_count(), weight(state)) for state in states]
    assert keys == sorted(keys)
    decoded: dict[int, dict[str, int]] = {}
    offset = 0
    for row, state in enumerate(states):
        degree = state.bit_count()
        if degree + 2 > 16:
            continue
        desired = weight(state)
        for axis in range(3):
            desired[axis] += 2
        target = key(degree + 2, desired)
        first = bisect.bisect_left(keys, target)
        last = bisect.bisect_right(keys, target)
        for cell in selected:
            if offset <= cell < offset + last - first:
                output = states[first + cell - offset]
                decoded[cell] = {
                    "source_fock_state": state,
                    "output_fock_state": output,
                    "output_charge": fock.charge(output),
                }
        offset += last - first
    assert offset == 1639960 and set(decoded) == set(selected)
    assert [(decoded[cell]["output_fock_state"], decoded[cell]["output_charge"])
            for cell in witness] == [
                (43694, 1), (44778, -2), (60078, 2), (43758, 0),
                (43758, 0), (44010, 0), (43710, 2), (43756, -1)]
    assert [(decoded[cell]["output_fock_state"], decoded[cell]["output_charge"])
            for cell in selected[-2:]] == [(6, 2), (9, -2)]
    assert all(abs(decoded[cell]["output_charge"]) != 6 for cell in witness)
    literal = grade12["branches"]["plus"]["literal_input_outputs"]
    assert literal == grade12["branches"]["minus"]["literal_input_outputs"]
    assert literal == [[0, 32771], [0, 296]]
    grade12_outputs = [{"output_fock_state": output, "output_charge": fock.charge(output)}
                       for _, output in literal]
    assert [item["output_charge"] for item in grade12_outputs] == [-1, -1]
    assert filtered["full_operator_nonzero_edges_by_absolute_charge"] == {"6": 720}
    report = {
        "schema": "p06-full-polynomial-filter-witness-charge-audit-v1",
        "passed": True,
        "longitudinal_weight_block_cells": offset,
        "grade10_witness_cells": witness,
        "grade10_decoded": {str(cell): decoded[cell] for cell in selected},
        "grade10_all_witness_outputs_killed_by_full_Fhat": True,
        "grade12_literal_outputs": grade12_outputs,
        "grade12_both_outputs_killed_by_full_Fhat": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SOURCE, GRADE10, GRADE12, FILTER, fock.PBW,
                                      Path(__file__))},
        "boundary": "Charge-filter scope correction on two saved witnesses. Other P06 gates require separate dependency review; no exclusion is reinstated.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "grade10_off_charge_rows": len(witness),
                      "grade12_off_charge_rows": len(literal)}))


if __name__ == "__main__":
    main()
