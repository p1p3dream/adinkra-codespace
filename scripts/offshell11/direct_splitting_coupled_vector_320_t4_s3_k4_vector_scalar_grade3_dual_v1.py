#!/usr/bin/env python3
"""Evaluate the four vector-k4 scalar channels on grade three and the dual."""

import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from math import lcm
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_t4_s3_grade5_frame_candidate_v1 as forwarder
import direct_splitting_coupled_vector_320_t4_s1_k5_old_targeted4_image_v1 as filtered
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PLAN = BASE / "coupled_vector_320_theta9_frame_query_plan_v1.json"
DUAL = BASE / "coupled_vector_320_t4_s3_grade4_full275_exact_separator_v1.json"
HIGH = BASE / "coupled_vector_320_theta10_highest_k4_scalar_v1.json"
PHASE = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json"
OUT = BASE / "coupled_vector_320_t4_s3_k4_vector_scalar_grade3_dual_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    plan, dual, high = [json.loads(path.read_text())
                        for path in (PLAN, DUAL, HIGH)]
    assert all(d["passed"] for d in (plan, dual, high))
    assert high["multiplicity"] == 2
    frame3 = [row for row in plan["rows"] if row["radical_degree"] == 3]
    frame4 = [row for row in plan["rows"] if row["radical_degree"] == 4]
    assert len(frame3) == 100 and len(frame4) == 136
    dual_terms = [(tuple(item[:4]), Fraction(item[4], item[5]))
                  for item in dual["dual_support"]]
    new_indices = {row[2] for row, _ in dual_terms if row[0] == -1}
    assert len(new_indices) == 34
    grade4_rows = {i: frame4[100 + i] for i in new_indices}
    physical_rows = frame3 + list(grade4_rows.values())
    keys = {(flat // 32, flat % 32, row["physical_mask"])
            for row in physical_rows for flat, *_ in row["covector"]}
    keys.update((row[0], row[1], row[2]) for row, _ in dual_terms
                if row[0] != -1)
    masks = {key[2] for key in keys}
    allowed = {mask | (1 << bit) for mask in masks for bit in range(32)
               if not mask & (1 << bit)}
    phase = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual_gamma = [c @ matrix @ (-c) for matrix in gamma]
    actions = {}
    for leg in (0, 1):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[leg] = c.astype(complex)
        projected, _ = jet.project(raw, dual_gamma, metric)
        actions[leg] = [[(a, alpha, old.gaussian(complex(projected[a][alpha, beta])))
                         for a in range(11) for alpha in range(32)
                         if projected[a][alpha, beta]]
                        for beta in range(32)]
    common = lcm(*(value.denominator for _, value in dual_terms))
    columns = []
    for copy, seed in enumerate(high["basis"]):
        for leg in (0, 1):
            records = [[[radical, active, coefficient, 1]
                        for radical, active, coefficient in seed]]
            source, bound, included = filtered.filtered_exact_source(
                records, [()], {(): {leg: 1}}, spinor, allowed)
            output = defaultdict(lambda: [0, 0])
            hits = forwarder.forward(source, {leg: actions[leg]}, keys, masks, output)
            grade3_values = []
            for row in frame3:
                re = im = 0
                for flat, wr, wi in row["covector"]:
                    a, alpha = divmod(flat, 32)
                    ar, ai = output[a, alpha, row["physical_mask"]]
                    re += wr * ar - wi * ai
                    im += wr * ai + wi * ar
                grade3_values.append([re, im])
            new_values = {}
            for i, row in grade4_rows.items():
                re = im = 0
                for flat, wr, wi in row["covector"]:
                    a, alpha = divmod(flat, 32)
                    ar, ai = output[a, alpha, row["physical_mask"]]
                    re += wr * ar - wi * ai
                    im += wr * ai + wi * ar
                new_values[i] = [re, im]
            response = 0
            for row, coefficient in dual_terms:
                value = (new_values[row[2]][row[3]] if row[0] == -1
                         else output[row[0], row[1], row[2]][row[3]])
                response += int(common * coefficient) * value
            label = f"vector_k4_scalar_copy{copy}_leg{leg}"
            columns.append({"label": label, "grade3_values": grade3_values,
                            "dual_response_times_common": response,
                            "source_keys": len(source),
                            "included_records": included,
                            "action_hits": hits, "source_bound": bound})
            print(label, len(source), hits,
                  sum(any(pair) for pair in grade3_values), response, flush=True)
    result = {
        "schema": "coupled-vector-320-t4-s3-k4-vector-scalar-grade3-dual-v1",
        "passed": True, "grade3_invariant_rows": 100,
        "dual_integer_multiplier": common,
        "columns": columns,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (PLAN, DUAL, HIGH, PHASE, Path(__file__))},
        "boundary": "Complete grade-three invariant frame and fixed dual response for the four vector-k4 scalar channels. No grade-three kernel or source-admissibility theorem follows from these four columns alone.",
    }
    OUT.write_text(json.dumps(result, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
