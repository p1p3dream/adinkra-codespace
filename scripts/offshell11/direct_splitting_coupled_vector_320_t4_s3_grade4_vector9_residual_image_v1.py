#!/usr/bin/env python3
"""Evaluate all vector-k5 vector9 channels on the failed grade-four rows."""

import gzip
import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_t4_s3_grade5_frame_candidate_v1 as forwarder
import direct_splitting_coupled_vector_320_t4_s4_mixed_full_replay_v1 as source_ops
import direct_splitting_coupled_vector_320_t4_s1_k5_old_targeted4_image_v1 as filtered
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PLAN = BASE / "coupled_vector_320_theta9_frame_query_plan_v1.json"
RESIDUAL = BASE / "coupled_vector_320_t4_s3_grade4_full_frame_join_v1.json"
SCREEN = BASE / "coupled_vector_320_t4_s2_joint_grade45_incremental_95f666cd014a_v2.json"
DESCENT = BASE / "coupled_vector_320_theta10_vector_descent_k5_v1.json"
PHASE = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json"
OUT = BASE / "coupled_vector_320_t4_s3_grade4_vector9_residual_image_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    plan, residual, screen, descent = [json.loads(path.read_text())
                                       for path in (PLAN, RESIDUAL, SCREEN, DESCENT)]
    assert all(d["passed"] for d in (plan, residual, screen, descent))
    frame = [row for row in plan["rows"] if row["radical_degree"] == 4]
    selected_rows = [row for i, row in enumerate(frame)
                     if residual["residual_frame_values"][i] != [0, 0]]
    assert len(frame) == 136 and len(selected_rows) == 36
    keys = {(flat // 32, flat % 32, row["physical_mask"])
            for row in selected_rows for flat, *_ in row["covector"]}
    masks = {key[2] for key in keys}
    allowed = {mask | (1 << bit) for mask in masks for bit in range(32)
               if not mask & (1 << bit)}
    scales = dict(zip(screen["column_labels"], screen["source_scales"]))
    labels = {name for name in scales if name.startswith("vector_k5_vector9_")}
    assert len(labels) == 13
    phase = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual = [c @ matrix @ (-c) for matrix in gamma]
    actions = {}
    for axis in range(2, 11):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[axis] = c.astype(complex)
        projected, _ = jet.project(raw, dual, metric)
        actions[axis] = [[(a, alpha, old.gaussian(complex(projected[a][alpha, beta])))
                          for a in range(11) for alpha in range(32)
                          if projected[a][alpha, beta]]
                         for beta in range(32)]
    exts = [(axis,) for axis in range(9)]
    transform = {ext: {2 + axis: value for axis, value in
                       adapter.vector_numerators(ext[0])}
                 for ext in exts}
    payload = ROOT / descent["payload"]
    assert sha(payload) == descent["payload_sha256"]
    with gzip.open(payload, "rt") as handle:
        records = json.load(handle)["rows"]
    columns = []
    for copy in range(13):
        label = f"vector_k5_vector9_copy{copy}"
        source = source_ops.combine(records, [(copy, scales[label])])
        assert all(item[3] == 1 for row in source for item in row)
        source, bound, included = filtered.filtered_exact_source(
            source, exts, transform, spinor, allowed)
        output = defaultdict(lambda: [0, 0])
        hits = forwarder.forward(source, actions, keys, masks, output)
        values = []
        for row in selected_rows:
            re = im = 0
            for flat, wr, wi in row["covector"]:
                a, alpha = divmod(flat, 32)
                ar, ai = output[a, alpha, row["physical_mask"]]
                re += wr * ar - wi * ai
                im += wr * ai + wi * ar
            values.append([re, im])
        columns.append({"label": label, "source_scale": scales[label],
                        "values": values, "source_keys": len(source),
                        "included_records": included, "action_hits": hits,
                        "source_bound": bound})
        print(label, len(source), hits,
              sum(any(pair) for pair in values), flush=True)
    report = {
        "schema": "coupled-vector-320-t4-s3-grade4-vector9-residual-image-v1",
        "passed": True, "residual_rows": list(range(100, 136)),
        "columns": columns,
        "nonzero_columns": sum(any(any(pair) for pair in item["values"])
                               for item in columns),
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (PLAN, RESIDUAL, SCREEN, DESCENT, payload,
                                      PHASE, Path(__file__))},
        "boundary": "Exact 13 vector-k5 vector9 images on the 36 failed grade-four invariant rows only. Guard and complete grade-four/five preservation are separate.",
    }
    OUT.write_text(json.dumps(report, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT), report["nonzero_columns"])


if __name__ == "__main__":
    main()
