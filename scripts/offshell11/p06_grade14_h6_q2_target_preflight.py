#!/usr/bin/env python3
"""Exact selected h6 target rows for the three large q2 theta18 sources."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
JETS = P06 / "actual-image-curvature-fourform-grade14-q2-h6-filtered-jets.json"
OUT = P06 / "actual-image-curvature-fourform-grade14-h6-q2-target-preflight.json"
ROWS = ((54817, 26898), (5864, 27070), (27031, 5739))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path, magic):
    blob = path.read_bytes()
    assert blob[:8] == magic
    n = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * n
    return dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(n))


def main():
    jets = json.loads(JETS.read_text())
    assert jets["passed"]
    pbw = fock.load_pbw()
    inverse = {state: i for i, state in enumerate(pbw[0])}
    entries = []
    for item in jets["entries"]:
        path = P06 / f"actual-image-curvature-fourform-grade14-{item['name']}-h6-forward-numerator.bin"
        numerator = read(path, b"P06F14O1")
        assert all(v % 128 == 0 for v in numerator.values())
        unit = {m: v // 128 for m, v in numerator.items()}
        prepared = fock.terms(sorted(unit.items()))
        rows = []
        for inp, out in ROWS:
            after = {}
            for state, factor in right_q.right_charge_input(inp).items():
                for target, value in fock.source_action(state, prepared).items():
                    after[target] = after.get(target, 0) + factor * value
            after = {k: v for k, v in after.items() if v}
            image, _ = right_q.left_f_after_t(after, pbw, inverse)
            rows.append({"input": inp, "output": out,
                         "value": image.get(out, 0), "after_T_support": len(after)})
        entries.append({"name": item["name"], "unit_terms": len(unit),
                        "forward_integer_scale": 128, "rows": rows,
                        "numerator_sha256": sha(path)})
        print(item["name"], len(unit), [r["value"] for r in rows], flush=True)
    receipt = {"schema": "p06-grade14-h6-q2-target-preflight-v1", "passed": True,
               "entries": entries,
               "operator_order": "right radical on input, then T, then left Fhat",
               "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in (JETS, fock.GAMMA, fock.PBW)},
               "scope": "Three q2 theta18 h6 raw target columns on three selected type768 rows. Complete six-column rank, h5 ambient correction and selector remain open."}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
