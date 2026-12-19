#!/usr/bin/env python3
"""Complete Fock-column target rank for four first-h8 geometric lines."""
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
OUT = P06 / "actual-image-curvature-fourform-grade14-h8-four-geometric-global-rank.json"
NAMES = ("q1-theta16-00100", "q3-theta20-00100", "q5-theta24-00100", "q7-theta28-00100")
SCALES = (256, 64, 16, 4)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(rows):
    return len(rref(rows, 4)[0]) if rows else 0


def main():
    pbw = fock.load_pbw()
    inverse = {state: i for i, state in enumerate(pbw[0])}
    rows = {}
    source_info = []
    for col, (name, scale) in enumerate(zip(NAMES, SCALES)):
        path = P06 / f"actual-image-curvature-fourform-grade14-{name}-h8-forward-numerator.bin"
        blob = path.read_bytes()
        assert blob[:8] == b"P06F14O1"
        n = struct.unpack_from("<I", blob, 8)[0]
        assert len(blob) == 12 + 12 * n
        records = []
        for i in range(n):
            mask, value = struct.unpack_from("<Iq", blob, 12 + 12 * i)
            assert value % scale == 0
            records.append((mask, value // scale))
        prepared = fock.terms(records)
        nonzero_inputs = 0
        for inp in range(1 << 16):
            after = {}
            for state, factor in right_q.right_charge_input(inp).items():
                for target, value in fock.source_action(state, prepared).items():
                    after[target] = after.get(target, 0) + factor * value
            after = {key: value for key, value in after.items() if value}
            image, _ = right_q.left_f_after_t(after, pbw, inverse)
            if image:
                nonzero_inputs += 1
            for out, value in image.items():
                rows.setdefault((inp, out), [0] * 4)[col] = value
        source_info.append({"name": name, "unit_terms": n, "nonzero_input_columns": nonzero_inputs,
                            "numerator_sha256": sha(path)})
        print(name, nonzero_inputs, len(rows), flush=True)
        del prepared, records
        gc.collect()
    selected = []
    matrix = []
    for (inp, out), values in sorted(rows.items()):
        if rank(matrix + [values]) > rank(matrix):
            selected.append({"input": inp, "output": out, "values": values})
            matrix.append(values)
    receipt = {"schema": "p06-grade14-h8-four-geometric-global-rank-v1", "passed": True,
               "source_names": list(NAMES), "sources": source_info,
               "all_fock_input_columns_scanned_per_source": 1 << 16,
               "distinct_nonzero_target_cells": len(rows),
               "selected_independent_rows": selected, "global_raw_target_rank": len(matrix),
               "operator_order": "right radical on input, then T, then left Fhat",
               "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (fock.GAMMA, fock.PBW)},
               "scope": "Exact all-column target rank for the four first-h8 geometric lines only. The independent q1 extra line and complete h7 correction remain open."}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(matrix))


if __name__ == "__main__":
    main()
