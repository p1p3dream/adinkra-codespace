#!/usr/bin/env python3
"""Bounded exact h6 target rows for the three small geometric sources."""
from __future__ import annotations

import hashlib
import json
import struct
import subprocess
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
JETS = P06 / "actual-image-curvature-fourform-grade14-h6-geometric-jets.json"
EXE = ROOT / "results/p06_grade14_filtered_rotor_generic"
OUT = P06 / "actual-image-curvature-fourform-grade14-h6-geometric-target-preflight.json"
ROWS = ((54817, 26898), (5864, 27070), (27031, 5739))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path, magic):
    blob = path.read_bytes()
    assert blob[:8] == magic
    count = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * count
    return dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(count))


def write(path, magic, records):
    path.write_bytes(magic + struct.pack("<I", len(records)) +
                     b"".join(struct.pack("<Iq", m, v) for m, v in sorted(records.items())))


def main():
    jets = json.loads(JETS.read_text())
    assert jets["passed"]
    gb = fock.GAMMA.read_bytes()
    assert gb[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gb, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    forward = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    choices = []
    for i in range(32):
        options = [(j, int(forward[j, i])) for j in range(32) if forward[j, i]]
        assert len(options) == 2
        choices.extend((*next(x for x in options if x[0] < 16),
                        *next(x for x in options if x[0] >= 16)))
    opts = P06 / "actual-image-curvature-fourform-grade14-h6-forward-options.bin"
    opts.write_bytes(struct.pack("<128i", *choices))
    states, starts, sizes, offsets, matrix = pbw = fock.load_pbw()
    inverse = {state: i for i, state in enumerate(states)}
    entries = []
    for item in jets["entries"]:
        split_path = ROOT / item["payload"]
        assert sha(split_path) == item["payload_sha256"]
        split = read(split_path, b"P06H14J1")
        source = P06 / f"actual-image-curvature-fourform-grade14-{item['name']}-h6-forward-input.bin"
        target = P06 / f"actual-image-curvature-fourform-grade14-{item['name']}-h6-forward-numerator.bin"
        write(source, b"P06F14I1", split)
        subprocess.run([str(EXE), str(source), str(opts), str(target), "-1"],
                       check=True, capture_output=True)
        numerator = read(target, b"P06F14O1")
        scale = 1 << (item["formal_degree"] // 2)
        assert all(v % scale == 0 for v in numerator.values())
        unit = {m: v // scale for m, v in numerator.items()}
        prepared = fock.terms(sorted(unit.items()))
        rows = []
        for inp, out in ROWS:
            after = {}
            for state, factor in right_q.right_charge_input(inp).items():
                for target_state, value in fock.source_action(state, prepared).items():
                    after[target_state] = after.get(target_state, 0) + factor * value
            after = {k: v for k, v in after.items() if v}
            image, _ = right_q.left_f_after_t(after, pbw, inverse)
            rows.append({"input": inp, "output": out,
                         "value": image.get(out, 0), "after_T_support": len(after)})
        entries.append({"name": item["name"], "split_terms": len(split),
                        "unit_terms": len(unit), "forward_integer_scale": scale,
                        "rows": rows, "numerator_sha256": sha(target)})
        print(item["name"], len(unit), [x["value"] for x in rows], flush=True)
    receipt = {"schema": "p06-grade14-h6-geometric-target-preflight-v1", "passed": True,
               "entries": entries,
               "operator_order": "right radical on input, then T, then left Fhat",
               "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in (JETS, EXE, fock.GAMMA, fock.PBW, opts)},
               "scope": "Three small geometric h6 target columns on three selected type768 rows. The three q2 theta18 h6 source columns, complete rank and h5 correction remain open."}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
