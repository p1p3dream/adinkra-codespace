#!/usr/bin/env python3
"""Grade-three image and separator response of old-k4 36/126 channels."""

import argparse
import gzip
import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from math import lcm
from pathlib import Path

import direct_splitting_coupled_vector_320_t4_s3_grade5_frame_candidate_v1 as forwarder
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
DUAL = BASE / "coupled_vector_320_t4_s3_grade4_full275_exact_separator_v1.json"
PHASE = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("branch", choices=("36", "126"))
    args = parser.parse_args()
    branch = args.branch
    out_path = BASE / f"coupled_vector_320_t4_s3_k4_old_{branch}_grade3_dual_image_v1.json"
    plan, dual = json.loads(PLAN.read_text()), json.loads(DUAL.read_text())
    assert plan["passed"] and dual["passed"]
    frame3 = [row for row in plan["rows"] if row["radical_degree"] == 3]
    frame4 = [row for row in plan["rows"] if row["radical_degree"] == 4]
    assert len(frame3) == 100 and len(frame4) == 136
    dual_terms = [(tuple(item[:4]), Fraction(item[4], item[5]))
                  for item in dual["dual_support"]]
    new_indices = {row[2] for row, _ in dual_terms if row[0] == -1}
    assert len(new_indices) == 34 and all(0 <= i < 36 for i in new_indices)
    grade4_rows = {i: frame4[100 + i] for i in new_indices}
    guard_terms = [(row, value) for row, value in dual_terms if row[0] != -1]
    assert len(guard_terms) == 1
    physical_rows = frame3 + list(grade4_rows.values())
    keys = {(flat // 32, flat % 32, row["physical_mask"])
            for row in physical_rows for flat, *_ in row["covector"]}
    keys.update((row[0], row[1], row[2]) for row, _ in guard_terms)
    masks = {key[2] for key in keys}
    allowed = {mask | (1 << bit) for mask in masks for bit in range(32)
               if not mask & (1 << bit)}
    phase = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual_gamma = [c @ matrix @ (-c) for matrix in gamma]
    projected = sextic.projected_actions(gamma, c, metric, dual_gamma)
    actions = {ext: [[(a, alpha, old.gaussian(value))
                      for a, alpha, value in row] for row in basis]
               for ext, basis in projected.items()}
    exts = list(itertools.combinations(range(9), lowering.LENGTHS[branch]))
    transform = {ext: old.vector_transport(ext, branch) for ext in exts}
    common = lcm(*(value.denominator for _, value in dual_terms))
    assert common > 0
    columns, seen = [], set()
    bindings = {PLAN, DUAL, PHASE, Path(__file__)}
    for path in sorted(BASE.glob(f"coupled_vector_320_t4_s1_old_transport_k4_{branch}_*_v1.json")):
        receipt = json.loads(path.read_text())
        assert receipt["passed"] and receipt["radical_degree"] == 4
        payload = ROOT / receipt["payload"]
        assert sha(payload) == receipt["payload_sha256"]
        bindings.update((path, payload))
        with gzip.open(payload, "rt") as handle:
            records = json.load(handle)["rows"]
        for index, copy in enumerate(receipt["copies"]):
            assert copy not in seen
            seen.add(copy)
            scale_path = BASE / f"coupled_vector_320_t4_s1_k4_old_{branch}_copy{copy}_targeted4_v1.json"
            scale_receipt = json.loads(scale_path.read_text())
            assert scale_receipt["passed"]
            scale = scale_receipt["integer_source_scale"]
            bindings.add(scale_path)
            source = source_ops.combine(records, [(index, scale)])
            assert all(item[3] == 1 for row in source for item in row)
            source, bound, included = filtered.filtered_exact_source(
                source, exts, transform, spinor, allowed)
            output = defaultdict(lambda: [0, 0])
            hits = forwarder.forward(source, actions, keys, masks, output)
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
                if row[0] == -1:
                    value = new_values[row[2]][row[3]]
                else:
                    value = output[row[0], row[1], row[2]][row[3]]
                response += int(common * coefficient) * value
            columns.append({"copy": copy, "source_scale": scale,
                            "grade3_values": grade3_values,
                            "dual_response_times_common": response,
                            "source_keys": len(source),
                            "included_records": included,
                            "action_hits": hits,
                            "source_bound": bound})
            print(branch, copy, len(source), hits,
                  sum(any(pair) for pair in grade3_values),
                  response != 0, flush=True)
    expected = 24 if branch == "36" else 30
    assert seen == set(range(expected)) and len(columns) == expected
    report = {
        "schema": "coupled-vector-320-t4-s3-k4-old36126-grade3-dual-image-v1",
        "passed": True, "branch": branch,
        "grade3_invariant_rows": 100,
        "dual_integer_multiplier": common,
        "columns": sorted(columns, key=lambda item: item["copy"]),
        "nonzero_dual_columns": sum(item["dual_response_times_common"] != 0
                                    for item in columns),
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in bindings},
        "boundary": "Complete grade-three invariant frame and fixed 35-support separator response for old-k4 36 or 126 channels. Kernel/image ranks and source admissibility are not inferred here. Other k4 channel families remain separate.",
    }
    out_path.write_text(json.dumps(report, sort_keys=True, separators=(",", ":")) + "\n")
    print(out_path.relative_to(ROOT), sha(out_path),
          report["nonzero_dual_columns"])


if __name__ == "__main__":
    main()
