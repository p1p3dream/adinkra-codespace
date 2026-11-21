#!/usr/bin/env python3
"""Sample exact h8 target rank for the five first-h8 source lines."""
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
Q1 = P06 / "actual-image-curvature-fourform-grade14-q1-h8-filtered-jets.json"
GEO = P06 / "actual-image-curvature-fourform-grade14-h8-geometric-first-jets.json"
PRE = P06 / "actual-image-curvature-fourform-grade14-h8-preflight.json"
OUT = P06 / "actual-image-curvature-fourform-grade14-h8-five-source-target-preflight.json"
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
    return len(rref(rows, 5)[0]) if rows else 0


def main():
    receipts = [json.loads(path.read_text()) for path in (Q1, GEO, PRE)]
    assert all(x["passed"] for x in receipts)
    names = [x["name"] for x in receipts[0]["entries"] + receipts[1]["entries"]]
    assert names == ["q1-theta16-00100", "q1-theta16-00100-copy1",
                     "q3-theta20-00100", "q5-theta24-00100", "q7-theta28-00100"]
    scales = [256, 256, 64, 16, 4]
    pbw = fock.load_pbw()
    inverse = {state: i for i, state in enumerate(pbw[0])}
    all_rows = {}
    sources = []
    for column, (name, scale) in enumerate(zip(names, scales)):
        path = P06 / f"actual-image-curvature-fourform-grade14-{name}-h8-forward-numerator.bin"
        records = read(path)
        assert all(value % scale == 0 for _, value in records)
        prepared = fock.terms((mask, value // scale) for mask, value in records)
        sources.append({"name": name, "unit_terms": len(prepared),
                        "forward_integer_scale": scale, "numerator_sha256": sha(path)})
        for inp in INPUTS:
            after = {}
            for state, factor in right_q.right_charge_input(inp).items():
                for target, value in fock.source_action(state, prepared).items():
                    after[target] = after.get(target, 0) + factor * value
            after = {key: value for key, value in after.items() if value}
            image, _ = right_q.left_f_after_t(after, pbw, inverse)
            for out, value in image.items():
                all_rows.setdefault((inp, out), [0] * 5)[column] = value
        print(name, len(prepared), len(all_rows), flush=True)
        del prepared, records
        gc.collect()
    candidates = sorted((key, values) for key, values in all_rows.items() if any(values))
    selected = []
    matrix = []
    for (inp, out), values in candidates:
        if rank(matrix + [values]) > rank(matrix):
            selected.append({"input": inp, "output": out, "values": values})
            matrix.append(values)
    receipt = {"schema": "p06-grade14-h8-five-source-target-preflight-v1", "passed": True,
               "source_names": names, "sources": sources,
               "sampled_input_states": list(INPUTS), "candidate_nonzero_rows": len(candidates),
               "selected_independent_rows": selected, "sampled_raw_target_rank": len(matrix),
               "operator_order": "right radical on input, then T, then left Fhat",
               "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (Q1, GEO, PRE, fock.GAMMA, fock.PBW)},
               "scope": "Raw first-h8 target rank on eight literal Fock inputs. Complete h7 correction, possible target relations outside tested inputs, and selector remain open."}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(matrix))


if __name__ == "__main__":
    main()
