#!/usr/bin/env python3
"""Add the accepted k4 correction to the complete grade-three invariant frame."""

import gzip
import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from math import lcm
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_t4_s3_grade5_frame_candidate_v1 as forwarder
import direct_splitting_coupled_vector_320_t4_s4_mixed_full_replay_v1 as source_ops
import direct_splitting_coupled_vector_320_t4_s1_k5_old_targeted4_image_v1 as filtered
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PLAN = BASE / "coupled_vector_320_theta9_frame_query_plan_v1.json"
PRIOR = BASE / "coupled_vector_320_t4_s3_frame_defect_v1.json"
SCREEN = BASE / "coupled_vector_320_t4_s3_on_s1_channel_screen_v1.json"
K4_SCALAR = BASE / "coupled_vector_320_theta10_highest_k4_scalar_v1.json"
PHASE = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json"
OUT = BASE / "coupled_vector_320_t4_s3_grade3_full_frame_k4_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    plan, prior, screen, high = [json.loads(path.read_text()) for path in
                                 (PLAN, PRIOR, SCREEN, K4_SCALAR)]
    assert all(row["passed"] for row in (plan, prior, screen, high))
    frame = [row for row in plan["rows"] if row["radical_degree"] == 3]
    assert len(frame) == 100
    keys = {(flat // 32, flat % 32, row["physical_mask"])
            for row in frame for flat, *_ in row["covector"]}
    masks = {key[2] for key in keys}
    allowed = {mask | (1 << bit) for mask in masks for bit in range(32)
               if not mask & (1 << bit)}
    coefficients = {term["label"]: Fraction(*term["coefficient"])
                    for term in screen["nonzero_terms"]}
    assert len(coefficients) == 29
    common = lcm(*(value.denominator for value in coefficients.values()))
    assert common == screen["common_integer_multiplier"]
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
    bindings = {PLAN, PRIOR, SCREEN, K4_SCALAR, PHASE, Path(__file__)}
    seen = set()
    groups = []
    for path in sorted(BASE.glob("coupled_vector_320_t4_s1_old_transport_k4_84_*_v1.json")):
        receipt = json.loads(path.read_text())
        assert receipt["passed"] and receipt["radical_degree"] == 4
        selected = []
        for index, copy in enumerate(receipt["copies"]):
            label = f"old_k4_84p_copy{copy}"
            if label not in coefficients:
                continue
            assert label not in seen
            seen.add(label)
            scale_path = BASE / f"coupled_vector_320_t4_s1_k4_old_84p_copy{copy}_targeted4_v1.json"
            scale = json.loads(scale_path.read_text())
            assert scale["passed"]
            bindings.add(scale_path)
            weight = common * coefficients[label] * scale["integer_source_scale"]
            assert weight.denominator == 1
            selected.append((index, int(weight)))
        if not selected:
            continue
        payload = ROOT / receipt["payload"]
        assert sha(payload) == receipt["payload_sha256"]
        bindings.update((path, payload))
        with gzip.open(payload, "rt") as handle:
            records = json.load(handle)["rows"]
        records = source_ops.combine(records, selected)
        exts = list(itertools.combinations(range(9), lowering.LENGTHS["84"]))
        transform = {ext: old.vector_transport(ext, "84p") for ext in exts}
        source, bound, included = filtered.filtered_exact_source(
            records, exts, transform, spinor, allowed)
        hits = forwarder.forward(source, actions, keys, masks, output)
        groups.append([path.name, len(selected), len(source), included, hits, bound])
        print("OLD", path.name, len(selected), len(source), hits, flush=True)
    assert high["multiplicity"] == 2
    for copy, seed in enumerate(high["basis"]):
        for leg in (0, 1):
            label = f"vector_k4_scalar_copy{copy}_leg{leg}"
            assert label in coefficients and label not in seen
            seen.add(label)
            weight = common * coefficients[label]
            assert weight.denominator == 1
            records = [[[radical, active, coefficient * int(weight), 1]
                        for radical, active, coefficient in seed]]
            source, bound, included = filtered.filtered_exact_source(
                records, [()], {(): {leg: 1}}, spinor, allowed)
            raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
            raw[leg] = c.astype(complex)
            projection, _ = jet.project(raw, dual, metric)
            vector_actions = {leg: [[(a, alpha,
                                     old.gaussian(complex(projection[a][alpha, beta])))
                                    for a in range(11) for alpha in range(32)
                                    if projection[a][alpha, beta]]
                                   for beta in range(32)]}
            hits = forwarder.forward(source, vector_actions, keys, masks, output)
            groups.append([label, 1, len(source), included, hits, bound])
            print("VECTOR", label, len(source), hits, flush=True)
    assert seen == set(coefficients)
    scale = common
    original_frame = [value for row, value in
                      zip(plan["rows"], prior["invariant_row_values"])
                      if row["radical_degree"] == 3]
    assert len(original_frame) == 100
    image_values, residual_values = [], []
    for index, row in enumerate(frame):
        re = im = 0
        for flat, wr, wi in row["covector"]:
            a, alpha = divmod(flat, 32)
            ar, ai = output[a, alpha, row["physical_mask"]]
            re += wr * ar - wi * ai
            im += wr * ai + wi * ar
        image_values.append([re, im])
        base = original_frame[index]
        residual_values.append([
            scale * base[0]
            + scale // common * re,
            scale * base[1]
            + scale // common * im,
        ])
    assert len(residual_values) == 100
    report = {
        "schema": "coupled-vector-320-t4-s3-grade4-full-frame-k4-v1",
        "passed": True,
        "integer_multiplier_of_original_defect": scale,
        "k4_source_terms": len(coefficients),
        "invariant_grade3_rows": 100,
        "nonzero_invariant_rows_after_k4": sum(any(pair) for pair in residual_values),
        "first_nonzero_invariant_rows_after_k4": [
            [i, *pair] for i, pair in enumerate(residual_values) if any(pair)][:8],
        "k4_image_frame_values": image_values,
        "residual_frame_values": residual_values,
        "groups": groups,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        "boundary": "Complete grade-three Spin9-invariant frame replay of the accepted 29 k4 terms added to the original defect and the current 119 k5/k6 terms. The 16-term k6 grade-five repair cannot affect grade four. Other radical grades and source/physical/off-shell gates remain open.",
    }
    OUT.write_text(json.dumps(report, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT), report["nonzero_invariant_rows_after_k4"])


if __name__ == "__main__":
    main()
