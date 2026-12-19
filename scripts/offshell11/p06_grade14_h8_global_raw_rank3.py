#!/usr/bin/env python3
"""Exact global h8 target rank from four geometric maps plus q1 extra."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
GEO = P06 / "actual-image-curvature-fourform-grade14-h8-four-geometric-global-rank.json"
DUAL = P06 / "actual-image-curvature-fourform-grade14-h8-q1-dual-target-probe.json"
PRE = P06 / "actual-image-curvature-fourform-grade14-h8-preflight.json"
OUT = P06 / "actual-image-curvature-fourform-grade14-h8-global-raw-rank3.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def det(a):
    return (a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
            - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]))


def dual_row(receipt, inp, out):
    return next(x for x in receipt["rows"] if x["input"] == inp and x["output"] == out)


def main():
    geo = json.loads(GEO.read_text())
    dual = json.loads(DUAL.read_text())
    pre = json.loads(PRE.read_text())
    assert geo["passed"] and dual["passed"] and pre["passed"]
    assert geo["global_raw_target_rank"] == 2
    assert geo["all_fock_input_columns_scanned_per_source"] == 65536
    geometric_rows = {(x["input"], x["output"]): x["values"]
                      for x in geo["selected_independent_rows"]}
    assert geometric_rows[(2452, 1641)] == [-356843520, 7434240, 8448000, 211200]
    assert geometric_rows[(5737, 5739)] == [-4638965760, -676515840, -30750720, -295680]
    # Independent direct unit-Fock evaluation of the third geometric q3 cell.
    path = P06 / "actual-image-curvature-fourform-grade14-q3-theta20-00100-h8-forward-numerator.bin"
    blob = path.read_bytes()
    assert blob[:8] == b"P06F14O1"
    n = struct.unpack_from("<I", blob, 8)[0]
    records = []
    for i in range(n):
        mask, value = struct.unpack_from("<Iq", blob, 12 + 12 * i)
        assert value % 64 == 0
        records.append((mask, value // 64))
    prepared = fock.terms(records)
    pbw = fock.load_pbw()
    inverse = {state: i for i, state in enumerate(pbw[0])}
    after = {}
    for state, factor in right_q.right_charge_input(54817).items():
        for target, value in fock.source_action(state, prepared).items():
            after[target] = after.get(target, 0) + factor * value
    after = {key: value for key, value in after.items() if value}
    image, _ = right_q.left_f_after_t(after, pbw, inverse)
    q3_third = image.get(26898, 0)
    assert q3_third == 14868480
    selected = []
    for inp, out, q1_geo, q3_geo in ((2452, 1641, -356843520, 7434240),
                                     (5737, 5739, -4638965760, -676515840),
                                     (54817, 26898, -713687040, q3_third)):
        row = dual_row(dual, inp, out)
        assert row["values"][0] == q1_geo
        selected.append({"input": inp, "output": out,
                         "columns_q1_geometric_q1_extra_q3_geometric": [q1_geo, row["values"][1], q3_geo]})
    matrix = [x["columns_q1_geometric_q1_extra_q3_geometric"] for x in selected]
    determinant = det(matrix)
    assert determinant == 358008099580214520053760000
    receipt = {"schema": "p06-grade14-h8-global-raw-rank3-v1", "passed": True,
               "five_complete_first_h8_source_names": pre["h8_first_source_names"],
               "all_fock_input_columns_scanned_for_four_geometric_sources": 65536,
               "four_geometric_global_target_rank": 2,
               "q1_extra_selected_target_rows": selected,
               "three_by_three_determinant": determinant,
               "complete_five_source_global_raw_target_rank": 3,
               "rank_argument": "The four geometric maps have global rank2 by exact all-column scan; adding one q1 extra map gives upper bound3. The exact selected 3x3 minor gives lower bound3.",
               "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in (GEO, DUAL, PRE, path, fock.PBW)},
               "scope": "Exact raw target-image rank at h8 on the five complete strict regular source channels. It does not account for ambient h7 correction or prove any selector reduction."}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
