#!/usr/bin/env python3
"""Exact vector k5 scalar images on the invariant theta-nine grade-four/five frame."""

import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_t4_s1_k4_old_targeted4_image_v1 as filtered
import direct_splitting_coupled_vector_320_t4_s4_selected_defect_v1 as prior
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PLAN = BASE / "coupled_vector_320_theta9_frame_query_plan_v1.json"
HIGHEST = BASE / "coupled_vector_320_theta10_highest_k5_scalar_v1.json"
PHASE = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json"
OUT = BASE / "coupled_vector_320_t4_s3_vector_scalar_frame_image_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    plan, highest = json.loads(PLAN.read_text()), json.loads(HIGHEST.read_text())
    assert plan["passed"] and highest["passed"] and highest["multiplicity"] == 5
    frame = [row for row in plan["rows"] if row["radical_degree"] in (4, 5)]
    assert len(frame) == 272
    keys = {(flat // 32, flat % 32, row["physical_mask"])
            for row in frame for flat, *_ in row["covector"]}
    masks = {key[2] for key in keys}
    allowed = {mask | (1 << beta) for mask in masks for beta in range(32)
               if not mask & (1 << beta)}
    phase = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual = [c @ x @ (-c) for x in gamma]
    actions = {}
    for leg in (0, 1):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[leg] = c.astype(complex)
        projection, _ = jet.project(raw, dual, metric)
        actions[leg] = [[(a, alpha, old.gaussian(complex(projection[a][alpha, beta])))
                         for a in range(11) for alpha in range(32)
                         if projection[a][alpha, beta]] for beta in range(32)]
    columns, stats = [], []
    for copy, seed in enumerate(highest["basis"]):
        records = [[[active, radical, coefficient, 1]
                    for radical, active, coefficient in seed]]
        assert all(len(item[0]) == len(item[1]) == 5 for item in records[0])
        for leg in (0, 1):
            source, bound, included = filtered.filtered_exact_source(
                records, [()], {(): {leg: 1}}, spinor, allowed)
            out = defaultdict(lambda: [0, 0])
            hits = 0
            for (ext, mask), pair in source.items():
                assert ext == leg
                for beta in range(32):
                    bit = 1 << beta
                    if not mask & bit:
                        continue
                    target = mask ^ bit
                    if target not in masks:
                        continue
                    sign = -1 if (mask & (bit - 1)).bit_count() & 1 else 1
                    for a, alpha, action in actions[leg][beta]:
                        key = (a, alpha, target)
                        if key not in keys:
                            continue
                        re, im = prior.mul(pair, action)
                        out[key][0] += sign * re
                        out[key][1] += sign * im
                        hits += 1
            values = []
            for row in frame:
                re = im = 0
                for flat, wr, wi in row["covector"]:
                    a, alpha = divmod(flat, 32)
                    ar, ai = out[a, alpha, row["physical_mask"]]
                    re += wr * ar - wi * ai
                    im += wr * ai + wi * ar
                values.append([re, im])
            assert len(values) == 272
            columns.append({"copy": copy, "leg": leg, "row_values": values})
            stats.append([copy, leg, len(source), included, hits, bound,
                          sum(any(v) for v in values[:136]),
                          sum(any(v) for v in values[136:])])
            print("COLUMN", copy, leg, *stats[-1][2:], flush=True)
    result = {"schema": "coupled-vector-320-t4-s3-vector-scalar-frame-image-v1",
              "passed": True, "invariant_rows_by_grade": {"4": 136, "5": 136},
              "source_columns": 10, "columns": columns, "stats": stats,
              "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in
                               (PLAN, HIGHEST, PHASE, Path(__file__))},
              "boundary": "Exact image of the ten vector-k5 scalar/null-leg correction channels on the full invariant grade-four/five target frame. No residual fit or full fourth-order correction is claimed."}
    OUT.write_text(json.dumps(result, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
