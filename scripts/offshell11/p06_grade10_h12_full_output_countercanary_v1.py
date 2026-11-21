#!/usr/bin/env python3
"""Unfiltered PBW countercanaries for two mis-scoped projected identities."""

import hashlib
import json
import struct
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
G10_OLD = BASE / "actual-image-curvature-fourform-grade10-h12-a-only-global-target-v1.json"
G10_UNIT = BASE / "actual-image-curvature-fourform-grade10-h12-a-only-unit-v1.bin"
G14_OLD = BASE / "actual-image-curvature-fourform-grade14-h6-geometric-global-identity.json"
G14_AUDIT = BASE / "actual-image-curvature-fourform-grade14-h6-geometric-global-independent-audit.json"
G10_OUT = BASE / "actual-image-curvature-fourform-grade10-h12-a-only-full-output-countercanary-v1.json"
REJECT = BASE / "actual-image-curvature-fourform-grade10-h12-grade14-h6-projected-identity-supersession-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    blob = path.read_bytes()
    assert blob[:8] == b"P06F14O1"
    count = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * count
    return dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(count))


def full_row(prepared, input_state, pbw, inverse):
    after = {}
    for state, factor in right_q.right_charge_input(input_state).items():
        for target, value in fock.source_action(state, prepared).items():
            after[target] = after.get(target, 0) + factor * value
    after = {state: value for state, value in after.items() if value}
    states, starts, sizes, offsets, matrix = pbw
    out = {}
    for state, coefficient in after.items():
        index = inverse[state]
        for j in range(sizes[index]):
            target_index = starts[index] + j
            target = states[target_index]
            raw = matrix[offsets[index] + j]
            assert raw % 256 == 0
            factor = raw // 256 + (660 if target_index == index else 0)
            if factor:
                out[target] = out.get(target, 0) + coefficient * factor
    return after, {state: value for state, value in out.items() if value}


def main():
    assert json.loads(G10_OLD.read_text())["passed"]
    assert json.loads(G14_OLD.read_text())["passed"]
    assert json.loads(G14_AUDIT.read_text())["passed"]
    pbw = fock.load_pbw()
    inverse = {state: i for i, state in enumerate(pbw[0])}
    g10_cells = read(G10_UNIT)
    assert len(g10_cells) == 16384
    after10, out10 = full_row(fock.terms(sorted(g10_cells.items())), 0, pbw, inverse)
    assert out10 == {2: 2980454400000, 32771: -1362493440000}
    names = ("q2-theta18-00010", "q4-theta22-00010", "q6-theta26-00010", "q8-theta30-00010")
    coefs = (-1, 36, -1584, 192192)
    scales = (128, 32, 8, 2)
    g14_cells = {}
    source_paths = []
    for name, coef, scale in zip(names, coefs, scales):
        path = BASE / f"actual-image-curvature-fourform-grade14-{name}-h6-forward-numerator.bin"
        source_paths.append(path)
        for mask, value in read(path).items():
            assert value % scale == 0
            g14_cells[mask] = g14_cells.get(mask, 0) + coef * (value // scale)
    g14_cells = {mask: value for mask, value in g14_cells.items() if value}
    assert len(g14_cells) == 16384
    after14, out14 = full_row(fock.terms(sorted(g14_cells.items())), 0, pbw, inverse)
    assert out14 == {2: 1324646400, 32771: 605552640}
    receipt = {
        "schema": "p06-grade10-h12-full-output-countercanary-v1",
        "passed": True,
        "literal_input": 0,
        "grade10_h12": {"unit_support": len(g10_cells), "after_T": sorted(map(list, after10.items())),
                        "full_Fhat_output": sorted(map(list, out10.items()))},
        "grade14_h6": {"unit_support": len(g14_cells), "after_T": sorted(map(list, after14.items())),
                        "full_Fhat_output": sorted(map(list, out14.items()))},
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (G10_OLD, G10_UNIT, G14_OLD, G14_AUDIT, fock.PBW, fock.GAMMA, *source_paths)},
        "scope": "Direct unfiltered archived PBW action on input zero. This disproves full-output identity for both old receipts. Their charge-six projected tests are not challenged.",
    }
    G10_OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    rejection = {
        "schema": "p06-projected-identity-supersession-v1",
        "passed": True,
        "countercanary_path": str(G10_OUT.relative_to(ROOT)),
        "countercanary_sha256": sha(G10_OUT),
        "invalid_full_output_identity_receipts": {str(p.relative_to(ROOT)): sha(p) for p in
                                                   (G10_OLD, G14_OLD, G14_AUDIT)},
        "reason": "The saved left_f_after_t evaluator and the grade-fourteen independent replay filter output states to absolute charge six. Full PBW output has nonzero charge-other cells on literal input zero.",
        "retained_scope": "Only the charge-six projected all-input zero and previously independent selected literal-row gates remain valid. No full-output identity or positive selector inference follows.",
    }
    REJECT.write_text(json.dumps(rejection, indent=2, sort_keys=True) + "\n")
    print(sha(G10_OUT), sha(REJECT))


if __name__ == "__main__":
    main()
