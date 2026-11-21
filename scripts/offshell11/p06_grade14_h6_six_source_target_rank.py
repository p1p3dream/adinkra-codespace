#!/usr/bin/env python3
"""Exact rank preflight for six normalized grade-14 h6 target columns."""
from __future__ import annotations

import gc
import hashlib
import json
import struct
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade18_geometric_stream_rank import rref

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
Q2 = P06 / "actual-image-curvature-fourform-grade14-q2-h6-filtered-jets.json"
GEO = P06 / "actual-image-curvature-fourform-grade14-h6-geometric-jets.json"
OUT = P06 / "actual-image-curvature-fourform-grade14-h6-six-source-target-rank.json"
INPUTS = (54817, 5864, 27031, 6169, 46241, 32389, 5992, 5737)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    blob = path.read_bytes()
    assert blob[:8] == b"P06F14O1"
    n = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * n
    return [struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(n)]


def rank(rows):
    return len(rref(rows, 6)[0]) if rows else 0


def main():
    q2 = json.loads(Q2.read_text())
    geo = json.loads(GEO.read_text())
    assert q2["passed"] and geo["passed"]
    names = [x["name"] for x in q2["entries"]] + [x["name"] for x in geo["entries"]]
    scales = [128] * 3 + [32, 8, 2]
    pbw = fock.load_pbw()
    inverse = {state: i for i, state in enumerate(pbw[0])}
    all_rows = {}
    counts = []
    for col, (name, scale) in enumerate(zip(names, scales)):
        path = P06 / f"actual-image-curvature-fourform-grade14-{name}-h6-forward-numerator.bin"
        records = read(path)
        assert all(v % scale == 0 for _, v in records)
        prepared = fock.terms((m, v // scale) for m, v in records)
        counts.append({"name": name, "unit_terms": len(prepared), "numerator_sha256": sha(path)})
        for inp in INPUTS:
            after = {}
            for state, factor in right_q.right_charge_input(inp).items():
                for target, value in fock.source_action(state, prepared).items():
                    after[target] = after.get(target, 0) + factor * value
            after = {k: v for k, v in after.items() if v}
            image, _ = right_q.left_f_after_t(after, pbw, inverse)
            for out, value in image.items():
                all_rows.setdefault((inp, out), [0] * 6)[col] = value
        print(name, len(prepared), len(all_rows), flush=True)
        del prepared, records
        gc.collect()
    candidates = sorted((key, values) for key, values in all_rows.items() if any(values))
    selected = []
    matrix = []
    for key, values in candidates:
        if rank(matrix + [values]) > rank(matrix):
            selected.append({"input": key[0], "output": key[1], "values": values})
            matrix.append(values)
    receipt = {"schema": "p06-grade14-h6-six-source-target-rank-v1", "passed": True,
               "names": names, "sources": counts,
               "input_states": list(INPUTS), "candidate_nonzero_rows": len(candidates),
               "selected_independent_rows": selected, "sampled_raw_target_rank": len(matrix),
               "operator_order": "right radical on input, then T, then left Fhat",
               "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in (Q2, GEO, fock.GAMMA, fock.PBW)},
               "scope": "Raw h6 target rank on eight fixed literal Fock inputs, across six normalized source columns. Full source projection, complete h5=N5+sN3+s²N1 correction, and selector remain open."}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(matrix))


if __name__ == "__main__":
    main()
