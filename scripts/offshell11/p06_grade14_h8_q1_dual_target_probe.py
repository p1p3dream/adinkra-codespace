#!/usr/bin/env python3
"""Dual exterior transform for selected q1 theta16 h8 target rows."""
from __future__ import annotations

import hashlib
import itertools
import json
import struct
import subprocess
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
JETS = P06 / "actual-image-curvature-fourform-grade14-q1-h8-filtered-jets.json"
EXE = ROOT / "results/p06_grade14_filtered_rotor_generic"
OUT = P06 / "actual-image-curvature-fourform-grade14-h8-q1-dual-target-probe.json"
ROWS = ((2452, 1641), (54817, 26898), (5864, 27070), (27031, 5739),
        (6169, 5739), (46241, 27058), (5737, 5739),
        (5992, 5673), (32389, 28566))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path, magic):
    blob = path.read_bytes()
    assert blob[:8] == magic
    n = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * n
    return dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(n))


def write(path, magic, records):
    path.write_bytes(magic + struct.pack("<I", len(records)) +
                     b"".join(struct.pack("<Iq", mask, value) for mask, value in sorted(records.items())))


def allowed_masks(source_state, target_state, degree):
    diff = source_state ^ target_state
    changed = diff.bit_count()
    if changed > degree or (degree - changed) % 2:
        return
    base = 0
    equal = []
    for mode in range(16):
        bit = 1 << mode
        if diff & bit:
            generator = mode if source_state & bit else 31 - mode
            base |= 1 << generator
        else:
            equal.append(mode)
    for pair_modes in itertools.combinations(equal, (degree - changed) // 2):
        mask = base
        for mode in pair_modes:
            mask |= (1 << mode) | (1 << (31 - mode))
        yield mask


def main():
    jets = json.loads(JETS.read_text())
    assert jets["passed"] and len(jets["entries"]) == 2
    gb = fock.GAMMA.read_bytes()
    assert gb[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gb, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    forward = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    transpose = forward.T
    options = []
    for j in range(32):
        choices = [(i, int(transpose[i, j])) for i in range(32) if transpose[i, j]]
        assert len(choices) == 2 and choices[0][0] < 16 <= choices[1][0]
        options.extend((*choices[0], *choices[1]))
    options_path = P06 / "actual-image-curvature-fourform-grade14-h8-dual-options.bin"
    options_path.write_bytes(struct.pack("<128i", *options))
    source_blocks = []
    for entry in jets["entries"]:
        path = ROOT / entry["payload"]
        assert sha(path) == entry["payload_sha256"]
        source_blocks.append((entry["name"], read(path, b"P06H14J1")))
    pbw = fock.load_pbw()
    states, starts, sizes, offsets, matrix = pbw
    wanted = {out for _, out in ROWS}
    reverse_rows = {out: [] for out in wanted}
    for index, state in enumerate(states):
        first, size = starts[index], sizes[index]
        for j in range(size):
            output_index = first + j
            output_state = states[output_index]
            if output_state not in wanted:
                continue
            assert matrix[offsets[index] + j] % 256 == 0
            factor = matrix[offsets[index] + j] // 256 + (660 if output_index == index else 0)
            if factor:
                reverse_rows[output_state].append((state, factor))
    for row in reverse_rows.values():
        row.sort()
    assert reverse_rows[26898] == [(26898, 660), (38433, -660)]
    assert reverse_rows[27070] == [(27070, 660), (38635, -660)]
    assert reverse_rows[5739] == [(5739, 660), (10647, 660)]
    output_rows = []
    for inp, out in ROWS:
        functional = {}
        right = right_q.right_charge_input(inp)
        for state, right_factor in right.items():
            for intermediate, fhat_factor in reverse_rows[out]:
                for mask in allowed_masks(state, intermediate, 16):
                    value = fock.source_action(state, fock.terms([(mask, 1)])).get(intermediate, 0)
                    if value:
                        functional[mask] = functional.get(mask, 0) + right_factor * fhat_factor * value
        functional = {m: v for m, v in functional.items() if v}
        input_path = P06 / f"actual-image-curvature-fourform-grade14-h8-q1-dual-row-{inp}-input.bin"
        image_path = P06 / f"actual-image-curvature-fourform-grade14-h8-q1-dual-row-{inp}-formal.bin"
        write(input_path, b"P06F14I1", functional)
        subprocess.run([str(EXE), str(input_path), str(options_path), str(image_path), "8"],
                       check=True, capture_output=True)
        dual = read(image_path, b"P06F14O1")
        values = []
        for name, source in source_blocks:
            numerator = sum(source.get(mask, 0) * coefficient for mask, coefficient in dual.items())
            assert numerator % 256 == 0
            values.append(numerator // 256)
        output_rows.append({"input": inp, "output": out,
                            "right_charge_support": len(right),
                            "fhat_reverse_row": [list(x) for x in reverse_rows[out]],
                            "unit_mask_functional_support": len(functional),
                            "dual_formal_support": len(dual),
                            "values": values,
                            "functional_sha256": sha(input_path),
                            "dual_sha256": sha(image_path)})
        print(inp, out, len(functional), len(dual), values, flush=True)
    # Cross-check the geometric q1 column against the separately assembled
    # full forward-rotor target values on these rows.
    assert [row["values"][0] for row in output_rows[:4]] == [-356843520, -713687040, 0, -9277931520]
    receipt = {"schema": "p06-grade14-h8-q1-dual-target-probe-v1", "passed": True,
               "source_names": [x[0] for x in source_blocks], "rows": output_rows,
               "method": "For each right-Q input and Fhat two-entry projector row, enumerate only unit exterior masks that can connect the two Fock states. Apply Λ(H^T) to this row functional, filter formal N8, pair with the split source, then divide by the exact rotor scale 256.",
               "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (JETS, EXE, fock.GAMMA, fock.PBW, options_path)},
               "scope": "Three selected h8 target rows for the two q1 theta16 source lines, with independent full-forward geometric cross-check. Other h8 source lines, complete h7 correction and selector remain open."}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
