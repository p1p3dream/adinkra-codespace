#!/usr/bin/env python3
"""Replay the 16-term old-k6 repair on the complete grade-five invariant frame."""

import gzip
import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from math import lcm
from pathlib import Path

import direct_splitting_coupled_vector_320_t4_s3_grade5_frame_candidate_v1 as candidate
import direct_splitting_coupled_vector_320_t4_s4_mixed_full_replay_v1 as source_ops
import direct_splitting_coupled_vector_320_t4_s1_k5_old_targeted4_image_v1 as filtered
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PLAN = BASE / "coupled_vector_320_theta9_frame_query_plan_v1.json"
PRIOR = BASE / "coupled_vector_320_t4_s3_grade5_frame_candidate_v1.json"
REPAIR = BASE / "coupled_vector_320_t4_s3_sixrow_old_repair_v1.json"
SOURCE = BASE / "coupled_vector_320_t4_s2_joint_grade45_incremental_95f666cd014a_v2.json"
PHASE = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json"
OUT = BASE / "coupled_vector_320_t4_s3_grade5_full_frame_repair_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    plan, prior, repair, screen = [json.loads(p.read_text())
                                   for p in (PLAN, PRIOR, REPAIR, SOURCE)]
    assert all(x["passed"] for x in (plan, prior, repair, screen))
    frame = [row for row in plan["rows"] if row["radical_degree"] == 5]
    assert len(frame) == 136
    keys = {(flat // 32, flat % 32, row["physical_mask"])
            for row in frame for flat, *_ in row["covector"]}
    assert len(keys) == 496
    masks = {key[2] for key in keys}
    allowed = {mask | (1 << bit) for mask in masks for bit in range(32)
               if not mask & (1 << bit)}
    scales = dict(zip(screen["column_labels"], screen["source_scales"]))
    weights = {item["label"]: Fraction(*item["integer_source_scaled_image_coefficient"])
               for item in repair["exact_repair_terms"]}
    assert len(weights) == 16 and all(label.startswith("old_k6_84p_") for label in weights)
    common = lcm(*(value.denominator for value in weights.values()))
    abstract = {label: int(common * weight * scales[label])
                for label, weight in weights.items()}
    assert all(common * weights[label] * scales[label] == value
               for label, value in abstract.items())
    phase = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual = [c @ matrix @ (-c) for matrix in gamma]
    projected = sextic.projected_actions(gamma, c, metric, dual)
    actions = {ext: [[(a, alpha, old.gaussian(value))
                      for a, alpha, value in row] for row in basis]
               for ext, basis in projected.items()}
    output = defaultdict(lambda: [0, 0])
    bindings = {PLAN, PRIOR, REPAIR, SOURCE, PHASE, Path(__file__)}
    groups, seen = [], set()
    for path in sorted(BASE.glob("coupled_vector_320_t4_s2_old_transport_k6_84_*_v1.json")):
        receipt = json.loads(path.read_text())
        assert receipt["passed"] and receipt["radical_degree"] == 6
        selected = []
        for index, copy in enumerate(receipt["copies"]):
            label = f"old_k6_84p_copy{copy}"
            if label in abstract:
                assert label not in seen
                seen.add(label)
                selected.append((index, abstract[label]))
        if not selected:
            continue
        payload = ROOT / receipt["payload"]
        assert sha(payload) == receipt["payload_sha256"]
        bindings.update((path, payload))
        with gzip.open(payload, "rt") as handle:
            records = json.load(handle)["rows"]
        records = source_ops.combine(records, selected)
        assert all(item[3] == 1 for row in records for item in row)
        exts = list(itertools.combinations(range(9), lowering.LENGTHS["84"]))
        transform = {ext: old.vector_transport(ext, "84p") for ext in exts}
        source, bound, included = filtered.filtered_exact_source(
            records, exts, transform, spinor, allowed)
        hits = candidate.forward(source, actions, keys, masks, output)
        groups.append([path.name, len(selected), len(source), included, hits, bound])
        print("GROUP", path.name, len(selected), len(source), hits, flush=True)
    assert seen == set(weights)
    image_values = []
    residual_values = []
    for index, row in enumerate(frame):
        re = im = 0
        for flat, wr, wi in row["covector"]:
            a, alpha = divmod(flat, 32)
            ar, ai = output[a, alpha, row["physical_mask"]]
            re += wr * ar - wi * ai
            im += wr * ai + wi * ar
        image_values.append([re, im])
        baseline = prior["frame_residual_values"][index]
        residual_values.append([common * baseline[0] + re,
                                common * baseline[1] + im])
    assert len(residual_values) == 136
    assert all(residual_values[index] == [0, 0]
               for index in (25, 29, 31, 57, 61, 63))
    report = {
        "schema": "coupled-vector-320-t4-s3-grade5-full-frame-repair-v1",
        "passed": True,
        "integer_multiplier_of_prior_candidate_residual": common,
        "repair_source_terms": len(weights),
        "invariant_grade5_rows": 136,
        "nonzero_invariant_rows_after_repair": sum(any(pair) for pair in residual_values),
        "first_nonzero_invariant_rows_after_repair": [
            [i, *pair] for i, pair in enumerate(residual_values) if any(pair)][:8],
        "repair_image_frame_values": image_values,
        "residual_frame_values": residual_values,
        "groups": groups,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        "boundary": "Complete 136-row Spin9-invariant grade-five replay of one 16-term old-k6 repair added to the current t4s3 candidate. Other radical grades and source/physical/off-shell gates remain open.",
    }
    OUT.write_text(json.dumps(report, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT), report["nonzero_invariant_rows_after_repair"])


if __name__ == "__main__":
    main()
