#!/usr/bin/env python3
"""Test the current fourth-order s3 candidate on all invariant grade-four rows."""

import gzip
import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from math import lcm
from pathlib import Path

import numpy as np
import orjson

import direct_splitting_coupled_vector_320_t4_s2_joint_grade45_incremental_exact_v2 as images
import direct_splitting_coupled_vector_320_t4_s4_mixed_full_replay_v1 as source_ops
import direct_splitting_coupled_vector_320_t4_s4_selected_defect_v1 as prior
import direct_splitting_coupled_vector_320_t4_s1_k5_old_targeted4_image_v1 as filtered
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PLAN = BASE / "coupled_vector_320_theta9_frame_query_plan_v1.json"
DEFECT = BASE / "coupled_vector_320_t4_s3_frame_defect_v1.json"
OLD_FIT = BASE / "coupled_vector_320_t4_s3_reused96_k5_exact_v1.json"
NEW_FIT = BASE / "coupled_vector_320_t4_s3_candidate_grade45_k56_exact_v1.json"
SOURCE = BASE / "coupled_vector_320_t4_s2_joint_grade45_incremental_95f666cd014a_v2.json"
PHASE = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json"
OUT = BASE / "coupled_vector_320_t4_s3_grade4_frame_candidate_k5_only_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    plan, defect, old_fit, new_fit, screen = [json.loads(p.read_text()) for p in
                                            (PLAN, DEFECT, OLD_FIT, NEW_FIT, SOURCE)]
    assert all(x["passed"] for x in (plan, defect, old_fit, new_fit, screen))
    rows = [(i, row) for i, row in enumerate(plan["rows"])
            if row["radical_degree"] == 4]
    assert len(rows) == 136
    keys = {(flat // 32, flat % 32, row["physical_mask"])
            for _, row in rows for flat, *_ in row["covector"]}
    assert len(keys) > 0
    masks = {key[2] for key in keys}
    allowed = {mask | (1 << bit) for mask in masks for bit in range(32)
               if not mask & (1 << bit)}
    # Both coefficient sets are expressed relative to the original defect.
    coefficients = defaultdict(Fraction)
    scales = {}
    for item in old_fit["terms"]:
        label = item["label"]
        coefficients[label] += Fraction(*item["integer_scaled_image_coefficient"])
        scales[label] = item["integer_source_scale"]
    for item in new_fit["terms"]:
        label = item["label"]
        coefficients[label] += Fraction(*item["incremental_image_coefficient"])
        assert label not in scales or scales[label] == item["source_scale"]
        scales[label] = item["source_scale"]
    coefficients = {label: value for label, value in coefficients.items() if value}
    assert len(coefficients) == 119
    saved_scales = dict(zip(screen["column_labels"], screen["source_scales"]))
    assert all(label in saved_scales and saved_scales[label] == scales[label]
               for label in coefficients)
    common = lcm(*(value.denominator for value in coefficients.values()))
    abstract = {label: int(common * value * scales[label])
                for label, value in coefficients.items()}
    assert all(common * value * scales[label] == abstract[label]
               for label, value in coefficients.items())
    phase = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual = [c @ x @ (-c) for x in gamma]
    projected = sextic.projected_actions(gamma, c, metric, dual)
    old_actions = {ext: [[(a, alpha, old.gaussian(value))
                          for a, alpha, value in row] for row in basis]
                   for ext, basis in projected.items()}
    output = defaultdict(lambda: [0, 0])
    bindings = {PLAN, DEFECT, OLD_FIT, NEW_FIT, SOURCE, PHASE, Path(__file__)}
    groups = []
    seen = set()
    for k, branch in ((5, "36"), (5, "126")):
        family = "84" if branch.startswith("84") else branch
        prefix = f"coupled_vector_320_t4_s{1 if k == 5 else 2}_old_transport_k{k}_{family}_"
        for path in sorted(BASE.glob(prefix + "*_v1.json")):
            receipt = json.loads(path.read_text())
            assert receipt["passed"]
            chosen = []
            for index, copy in enumerate(receipt["copies"]):
                label = f"old_k{k}_{branch}_copy{copy}"
                if label in abstract:
                    assert label not in seen
                    seen.add(label)
                    chosen.append((index, abstract[label]))
            if not chosen:
                continue
            payload = ROOT / receipt["payload"]
            assert sha(payload) == receipt["payload_sha256"]
            bindings.update((path, payload))
            with gzip.open(payload, "rt") as handle:
                records = orjson.loads(handle.read())["rows"]
            records = source_ops.combine(records, chosen)
            assert all(item[3] == 1 for row in records for item in row)
            exts = list(itertools.combinations(range(9), lowering.LENGTHS[family]))
            transform = {ext: old.vector_transport(ext, branch) for ext in exts}
            source, bound, included = filtered.filtered_exact_source(
                records, exts, transform, spinor, allowed)
            hits = forward(source, old_actions, keys, masks, output)
            groups.append([k, branch, len(chosen), len(source), included, hits, bound])
            print("OLD", k, branch, len(chosen), len(source), hits, flush=True)
    descent_path = BASE / "coupled_vector_320_theta10_vector_descent_k5_v1.json"
    descent = json.loads(descent_path.read_text())
    assert descent["passed"]
    payload = ROOT / descent["payload"]
    assert sha(payload) == descent["payload_sha256"]
    bindings.update((descent_path, payload))
    with gzip.open(payload, "rt") as handle:
        records = orjson.loads(handle.read())["rows"]
    chosen = []
    for copy in range(13):
        label = f"vector_k5_vector9_copy{copy}"
        if label in abstract:
            seen.add(label)
            chosen.append((copy, abstract[label]))
    assert len(chosen) == 10
    records = source_ops.combine(records, chosen)
    exts = [(axis,) for axis in range(9)]
    transform = {ext: {2 + axis: value
                       for axis, value in adapter.vector_numerators(ext[0])}
                 for ext in exts}
    source, bound, included = filtered.filtered_exact_source(
        records, exts, transform, spinor, allowed)
    vector_actions = {}
    for axis in range(2, 11):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[axis] = c.astype(complex)
        projection, _ = jet.project(raw, dual, metric)
        vector_actions[axis] = [[(a, alpha, old.gaussian(complex(projection[a][alpha, beta])))
                                 for a in range(11) for alpha in range(32)
                                 if projection[a][alpha, beta]]
                                for beta in range(32)]
    hits = forward(source, vector_actions, keys, masks, output)
    groups.append([5, "vector9", len(chosen), len(source), included, hits, bound])
    print("VECTOR", len(chosen), len(source), hits, flush=True)
    assert seen == {label for label in abstract if label.startswith("old_k5_") or label.startswith("vector_k5_")}
    original = {(a, alpha, mask): (re, im)
                for a, alpha, mask, re, im in defect["nonzero_raw_target_values"]}
    residual = {key: (common * original.get(key, (0, 0))[0] + output[key][0],
                      common * original.get(key, (0, 0))[1] + output[key][1])
                for key in keys}
    frame_values = []
    for _, row in rows:
        re = im = 0
        for flat, wr, wi in row["covector"]:
            a, alpha = divmod(flat, 32)
            ar, ai = residual[a, alpha, row["physical_mask"]]
            re += wr * ar - wi * ai
            im += wr * ai + wi * ar
        frame_values.append([re, im])
    assert len(frame_values) == 136
    report = {"schema": "coupled-vector-320-t4-s3-grade5-frame-candidate-v1",
              "passed": True, "integer_multiplier_of_original_defect": common,
              "source_channels": len(coefficients),
              "skipped_k6_source_channels": sum(label.startswith("old_k6_") for label in coefficients),
              "invariant_grade4_rows": 136,
              "nonzero_invariant_rows": sum(any(pair) for pair in frame_values),
              "first_nonzero_invariant_rows": [[i, *pair] for i, pair in enumerate(frame_values)
                                                 if any(pair)][:8],
              "frame_residual_values": frame_values,
              "nonzero_raw_target_cells": sum(any(pair) for pair in residual.values()),
              "groups": groups,
              "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in bindings},
              "boundary": "Complete Spin9-invariant grade-four replay of the original defect plus combined k5 terms only. The 47 old-k6 terms are omitted because one theta derivative cannot lower radical degree six to target grade four. The accepted 29 k4 terms must be added before testing the corrected representative."}
    OUT.write_text(json.dumps(report, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT), report["nonzero_invariant_rows"])


def forward(source, actions, keys, masks, output):
    hits = 0
    for (ext, mask), pair in source.items():
        for beta in range(32):
            bit = 1 << beta
            if not mask & bit:
                continue
            target = mask ^ bit
            if target not in masks:
                continue
            sign = -1 if (mask & (bit - 1)).bit_count() & 1 else 1
            for a, alpha, action in actions[ext][beta]:
                key = (a, alpha, target)
                if key not in keys:
                    continue
                re, im = prior.mul(pair, action)
                output[key][0] += sign * re
                output[key][1] += sign * im
                hits += 1
    return hits


if __name__ == "__main__":
    main()
