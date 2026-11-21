#!/usr/bin/env python3
"""Evaluate old k5 36/126 channels on the 36 failed grade-four rows."""

import argparse
import gzip
import hashlib
import itertools
import json
from collections import defaultdict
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
RESIDUAL = BASE / "coupled_vector_320_t4_s3_grade4_full_frame_join_v1.json"
SCREEN = BASE / "coupled_vector_320_t4_s2_joint_grade45_incremental_95f666cd014a_v2.json"
PHASE = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("branch", choices=("36", "126"))
    args = parser.parse_args()
    branch = args.branch
    out_path = BASE / f"coupled_vector_320_t4_s3_grade4_old_k5_{branch}_residual_image_v1.json"
    plan, residual, screen = [json.loads(path.read_text())
                              for path in (PLAN, RESIDUAL, SCREEN)]
    assert all(d["passed"] for d in (plan, residual, screen))
    frame = [row for row in plan["rows"] if row["radical_degree"] == 4]
    assert len(frame) == 136
    selected_rows = [row for i, row in enumerate(frame)
                     if residual["residual_frame_values"][i] != [0, 0]]
    assert len(selected_rows) == 36
    keys = {(flat // 32, flat % 32, row["physical_mask"])
            for row in selected_rows for flat, *_ in row["covector"]}
    masks = {key[2] for key in keys}
    allowed = {mask | (1 << bit) for mask in masks for bit in range(32)
               if not mask & (1 << bit)}
    scales = dict(zip(screen["column_labels"], screen["source_scales"]))
    labels = {name for name in scales if name.startswith(f"old_k5_{branch}_")}
    expected = 24 if branch == "36" else 38
    assert len(labels) == expected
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
    exts = list(itertools.combinations(range(9), lowering.LENGTHS[branch]))
    transform = {ext: old.vector_transport(ext, branch) for ext in exts}
    columns = []
    bindings = {PLAN, RESIDUAL, SCREEN, PHASE, Path(__file__)}
    seen = set()
    for path in sorted(BASE.glob(f"coupled_vector_320_t4_s1_old_transport_k5_{branch}_*_v1.json")):
        receipt = json.loads(path.read_text())
        assert receipt["passed"] and receipt["radical_degree"] == 5
        payload = ROOT / receipt["payload"]
        assert sha(payload) == receipt["payload_sha256"]
        bindings.update((path, payload))
        with gzip.open(payload, "rt") as handle:
            records = json.load(handle)["rows"]
        for index, copy in enumerate(receipt["copies"]):
            label = f"old_k5_{branch}_copy{copy}"
            assert label in labels and label not in seen
            seen.add(label)
            source = source_ops.combine(records, [(index, scales[label])])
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
    assert seen == labels and len(columns) == expected
    report = {
        "schema": "coupled-vector-320-t4-s3-grade4-old36126-residual-image-v1",
        "passed": True, "branch": branch, "residual_rows": list(range(100, 136)),
        "columns": sorted(columns, key=lambda item: item["label"]),
        "nonzero_columns": sum(any(any(pair) for pair in item["values"])
                               for item in columns),
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in bindings},
        "boundary": "Exact old-k5 36 or 126 channel image on the 36 failed grade-four invariant rows only. A fit here must also preserve all other grade-four rows, closed grade-five rows, and lower source conditions.",
    }
    out_path.write_text(json.dumps(report, sort_keys=True, separators=(",", ":")) + "\n")
    print(out_path.relative_to(ROOT), sha(out_path), report["nonzero_columns"])


if __name__ == "__main__":
    main()
