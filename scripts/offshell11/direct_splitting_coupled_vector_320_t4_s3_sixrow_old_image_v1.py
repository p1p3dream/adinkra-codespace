#!/usr/bin/env python3
"""All old k5/k6 source-column images on the six failed invariant rows."""

import gzip
import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

try:
    import orjson
except ImportError:
    orjson = None

import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import direct_splitting_coupled_vector_320_t4_s4_selected_defect_v1 as prior
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PLAN = BASE / "coupled_vector_320_theta9_frame_query_plan_v1.json"
SOURCE = BASE / "coupled_vector_320_t4_s2_joint_grade45_incremental_95f666cd014a_v2.json"
PHASE = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json"
OUT = BASE / "coupled_vector_320_t4_s3_sixrow_old_image_v1.json"
ROW_INDICES = (25, 29, 31, 57, 61, 63)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_payload(path):
    with gzip.open(path, "rb") as handle:
        content = handle.read()
    return (orjson.loads(content) if orjson else json.loads(content))["rows"]


def main():
    plan, screen = json.loads(PLAN.read_text()), json.loads(SOURCE.read_text())
    assert plan["passed"] and screen["passed"]
    frame = [row for row in plan["rows"] if row["radical_degree"] == 5]
    assert len(frame) == 136
    chosen_rows = [frame[index] for index in ROW_INDICES]
    query = defaultdict(list)
    for row_index, row in enumerate(chosen_rows):
        for flat, wr, wi in row["covector"]:
            a, alpha = divmod(flat, 32)
            query[a, alpha, row["physical_mask"]].append((row_index, wr, wi))
    target_masks = {row["physical_mask"] for row in chosen_rows}
    allowed = {mask | (1 << beta) for mask in target_masks
               for beta in range(32) if not mask & (1 << beta)}
    scales = dict(zip(screen["column_labels"], screen["source_scales"]))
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
    bindings = {PLAN, SOURCE, PHASE, Path(__file__)}
    columns = {}
    stats = []
    for k in (5, 6):
        for family in ("36", "84", "126"):
            prefix = f"coupled_vector_320_t4_s{1 if k == 5 else 2}_old_transport_k{k}_{family}_"
            paths = sorted(BASE.glob(prefix + "*_v1.json"))
            assert paths, (k, family)
            branches = ("84p", "84n") if family == "84" else (family,)
            exts = list(itertools.combinations(range(9), lowering.LENGTHS[family]))
            for path in paths:
                receipt = json.loads(path.read_text())
                assert receipt["passed"] and receipt["radical_degree"] == k
                payload = ROOT / receipt["payload"]
                assert sha(payload) == receipt["payload_sha256"]
                bindings.update((path, payload))
                records = load_payload(payload)
                assert len(records) == len(exts)
                for branch in branches:
                    transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
                    for index, copy in enumerate(receipt["copies"]):
                        label = f"old_k{k}_{branch}_copy{copy}"
                        if label not in scales:
                            continue
                        scale = scales[label]
                        source = defaultdict(lambda: [0, 0])
                        included = 0
                        for ext in exts:
                            paired, form_metric = old.inverse_form_metric(ext)
                            row_index = exts.index(paired)
                            forms = [(form, old.gaussian(complex(value)))
                                     for form, value in transformed[ext].items()]
                            for radical, active, numerator, denominator in records[row_index][index]:
                                mapped = [spinor[0][i] for i in radical] + [spinor[1][i] for i in active]
                                labels = tuple(i for i, _ in mapped)
                                mask = sum(1 << i for i in labels)
                                if mask not in allowed:
                                    continue
                                orientation = old.sign(labels)
                                assert orientation and (scale * numerator) % denominator == 0
                                pair = (form_metric * orientation * (scale * numerator // denominator), 0)
                                for _, value in mapped:
                                    pair = prior.mul(pair, old.gaussian(complex(*value)))
                                for form, external in forms:
                                    re, im = prior.mul(pair, external)
                                    source[form, mask][0] += re
                                    source[form, mask][1] += im
                                included += 1
                        result = [[0, 0] for _ in ROW_INDICES]
                        hits = 0
                        for (form, mask), pair in source.items():
                            if pair == [0, 0]:
                                continue
                            for beta in range(32):
                                bit = 1 << beta
                                if not mask & bit:
                                    continue
                                target = mask ^ bit
                                if target not in target_masks:
                                    continue
                                sign = -1 if (mask & (bit - 1)).bit_count() & 1 else 1
                                for a, alpha, action in actions[form][beta]:
                                    for row_index, wr, wi in query.get((a, alpha, target), ()):
                                        re, im = prior.mul(pair, action)
                                        re *= sign
                                        im *= sign
                                        result[row_index][0] += wr * re - wi * im
                                        result[row_index][1] += wr * im + wi * re
                                        hits += 1
                        assert label not in columns
                        columns[label] = result
                        stats.append([label, len(source), included, hits])
                print("RECEIPT", k, family, path.name, len(columns), flush=True)
    expected = {label for label in scales if label.startswith(("old_k5_", "old_k6_"))}
    assert set(columns) == expected and len(columns) == 248
    result = {
        "schema": "coupled-vector-320-t4-s3-sixrow-old-image-v1",
        "passed": True,
        "frame_grade5_row_indices": list(ROW_INDICES),
        "old_source_columns": len(columns),
        "source_image_scale": "per-column integer source scale from saved 275-column guard inventory",
        "columns": columns,
        "stats": stats,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        "boundary": "All 248 old four-form k5/k6 correction columns on six failed invariant rows. Vector-parent columns and the existing 192-row guard are separate; no repair or obstruction is inferred from this image alone.",
    }
    OUT.write_text(json.dumps(result, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
