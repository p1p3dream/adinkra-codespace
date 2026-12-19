#!/usr/bin/env python3
"""Exact two-rotor full-output h6 target map on four primitive q3 channels."""
from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import itertools
import json
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
from p06_grade14_h8_q1_dual_target_probe import read
from p06_grade16_aux_hook_independent_audit import reconstruct
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_psi_gamma_traceless_highest import source_step
from p06_grade12_h15_h17_pair_rotor_independent_audit import selected_radical
from p06_grade10_selected8_h4_fulloutput_independent_v1 import factorized_unit_numerator


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
SOURCE = P06 / "actual-image-curvature-fourform-grade10-q3-theta16-primitive-sources.json"
DUAL = P06 / "actual-image-curvature-fourform-grade10-h6-two-rotor-dual-independent-v1.json"
FIRST = P06 / "actual-image-curvature-fourform-grade10-h6-q3-index4-input0-allcharge-v1.json"
RESIDUAL = P06 / "actual-image-curvature-fourform-grade10-selected8-h4-conditional-residual2-height-preflight-v1.json"
H4 = P06 / "actual-image-curvature-fourform-grade10-selected8-h4-six-row-necessary-binder-v1.json"
OLD = P06 / "actual-image-curvature-fourform-grade10-h6-q3-four-input0-allcharge-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade10-h6-q3-four-input0-allcharge-v2.json"


def sha(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def rank(rows: list[list[Fraction]]) -> int:
    pivots = {}
    for source in rows:
        row = source[:]
        for pivot in sorted(pivots):
            if row[pivot]:
                scale = row[pivot]
                row = [a - scale * b for a, b in zip(row, pivots[pivot])]
        pivot = next((i for i, value in enumerate(row) if value), None)
        if pivot is not None:
            scale = row[pivot]
            pivots[pivot] = [value / scale for value in row]
    return len(pivots)


def main() -> None:
    assert not OUT.exists()
    source, dual, first, residual, h4 = (json.loads(path.read_text()) for path in
                                         (SOURCE, DUAL, FIRST, RESIDUAL, H4))
    old = json.loads(OLD.read_text())
    assert all(item["passed"] for item in (source, dual, first, residual, h4))
    assert len(source["entries"]) == 4
    gamma = np.frombuffer(fock.GAMMA.read_bytes(), dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    h = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    signs = [int(h[16 + i, i]) for i in range(16)]
    local = [(int(h[i, i]), int(h[i, 16 + i]), int(h[16 + i, i]), int(h[16 + i, 16 + i]))
             for i in range(16)]
    assert all(a == d == 1 and b == -c and abs(c) == 1 for a, b, c, d in local)
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    inverse = {state: index for index, state in enumerate(states)}
    channels = []
    targets = []
    for index, entry in enumerate(source["entries"], start=4):
        path = ROOT / entry["payload"]
        assert sha(path) == entry["payload_sha256"]
        cyclic = read(path, b"P06PSGH1")
        theta = reconstruct(cyclic, 16, -1)
        for root in (2, 1, 0):
            theta = source_step(theta, root, False)
        formal = formal_from_theta(theta, 16)
        assert len(formal) == entry["D5_support"]
        split_meta, numerator = selected_radical(formal, 6, signs, materialize=True)
        assert numerator is not None and all(value % 2 == 0 for value in numerator.values())
        split = {mask: value // 2 for mask, value in numerator.items() if value}
        unit, groups = factorized_unit_numerator(split, local)
        after = defaultdict(int)
        items = iter(unit.items())
        while batch := list(itertools.islice(items, 100000)):
            for state, value in fock.source_action(32768, fock.terms(batch)).items():
                after[state] += value
        after = {state: value for state, value in after.items() if value}
        output = defaultdict(int)
        for state, value in after.items():
            row = inverse[state]
            for j in range(sizes[row]):
                column = starts[row] + j
                raw = matrix[offsets[row] + j]
                assert raw % 256 == 0
                fhat = raw // 256 + (660 if row == column else 0)
                if fhat:
                    output[states[column]] -= value * fhat
        assert all(value % 256 == 0 for value in output.values())
        output = {state: value // 256 for state, value in output.items() if value}
        if index == 4:
            assert output == dict(first["full_fhat_outputs"])
        targets.append(output)
        channels.append({"source_index": index, "name": entry["name"],
                         "payload_sha256": sha(path), "formal_terms": len(formal),
                         "split_meta": split_meta, "split_terms": len(split),
                         "unit_pair_groups": groups, "unit_terms": len(unit),
                         "after_t_nonzero": len(after), "full_target_nonzero": len(output),
                         "row_0_578": output.get(578, 0),
                         "full_fhat_outputs": [[state, value] for state, value in sorted(output.items())]})
        print(index, len(split), len(unit), len(output), output.get(578, 0), flush=True)
    # Independent two-stage adjoint dual values are a nontrivial cross-check.
    assert [item["row_0_578"] for item in channels] == [
        row["two_rotor_raw_target_value"] for row in dual["rows"]]
    assert old["passed"] and len(old["source_channels"]) == 4
    for new, prior in zip(channels, old["source_channels"]):
        assert {k: v for k, v in new.items() if k != "full_fhat_outputs"} == prior
    outputs = sorted(set().union(*(set(item) for item in targets)))
    branches = {}
    for sign in ("plus", "minus"):
        basis = [[Fraction(x) for x in row] for row in
                 residual["branches"][sign]["conditional_full38_residual_basis"]]
        assert len(basis) == 2 and all(len(row) == 38 for row in basis)
        rows = [[sum(basis[k][4+j] * targets[j].get(state, 0) for j in range(4))
                 for k in range(2)] for state in outputs]
        nonzero = [(state, row) for state, row in zip(outputs, rows) if any(row)]
        pivots = []
        chosen = []
        for state, row in nonzero:
            if rank(chosen + [row]) > len(chosen):
                pivots.append(state)
                chosen.append(row)
            if len(chosen) == 2:
                break
        branches[sign] = {"input0_output_support": len(nonzero),
                          "input0_raw_target_rank_on_residual2": rank(rows),
                          "independent_output_states": pivots,
                          "independent_exact_rows": [[str(x) for x in row] for row in chosen],
                          "all_nonzero_output_rows": [[state, *[str(x) for x in row]]
                                                      for state, row in nonzero]}
    result = {
        "schema": "p06-grade10-h6-q3-four-input0-allcharge-v2",
        "passed": True,
        "source_channels": channels,
        "union_output_support": len(outputs),
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (SOURCE, DUAL, FIRST, RESIDUAL, H4, OLD, fock.GAMMA, fock.PBW)},
        "scope": "Complete two-stage filtered-radical and unit rotor, right-Q input zero, and full all-output-charge PBW Fhat on all four primitive q3 theta16 h6 sources. Exact projection on the conditional h4 residual two-plane. Ambient h5 correction and other Fock inputs remain open; no selector reduction is inferred.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT), flush=True)


if __name__ == "__main__":
    main()
