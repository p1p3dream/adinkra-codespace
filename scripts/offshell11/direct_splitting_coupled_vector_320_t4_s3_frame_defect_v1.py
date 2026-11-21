#!/usr/bin/env python3
"""Evaluate the fourth-order s3 defect only on the complete invariant frame."""

import gzip
import hashlib
import itertools
import json
import math
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_t4_s3_selected_defect_v1 as archived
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
MANIFEST = BASE / "coupled_vector_320_t4_cubic_source_manifest_v1.json"
HIGHEST = BASE / "coupled_vector_320_theta8_highest_k4_scalar_v1.json"
OUT = BASE / "coupled_vector_320_t4_s3_frame_defect_v1.json"
OLD_DEFECT = BASE / "coupled_vector_320_t4_s3_selected_defect_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    plan = json.loads(PLAN.read_text())
    manifest = json.loads(MANIFEST.read_text())
    high = json.loads(HIGHEST.read_text())
    assert plan["passed"] and manifest["passed"] and high["passed"]
    scale = 840 * math.lcm(manifest["common_denominator_by_coefficient"]["2"],
                           manifest["common_denominator_by_coefficient"]["3"])
    grouped = defaultdict(list)
    for power, axis in ((2, "w1"), (3, "v1")):
        for *label, numerator, denominator in manifest["terms"][str(power)]:
            assert scale % denominator == 0
            kind, k = label[:2]
            branch = label[2] if kind == "old" else label[3]
            grouped[axis, kind, k, branch].append((label, numerator * (scale // denominator)))
    keys = {(flat // 32, flat % 32, row["physical_mask"])
            for row in plan["rows"] for flat, *_ in row["covector"]}
    assert len(keys) == 2412
    masks = {key[2] for key in keys}
    allowed = {mask ^ (1 << rho) for mask in masks for rho in range(32)
               if mask & (1 << rho)}
    phase_path = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json"
    phase = json.loads(phase_path.read_text())["abstract_spinor_phase_from_physical"]
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual = [c @ x @ (-c) for x in gamma]
    projected = sextic.projected_actions(gamma, c, metric, dual)
    actions = {ext: [[(a, alpha, old.gaussian(value))
                      for a, alpha, value in row] for row in rows]
               for ext, rows in projected.items()}
    for leg in (0, 1):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[leg] = c.astype(complex)
        projection, _ = jet.project(raw, dual, metric)
        actions[leg] = [[(a, alpha, old.gaussian(projection[a][alpha, beta]))
                         for a in range(11) for alpha in range(32)
                         if projection[a][alpha, beta]] for beta in range(32)]
    paction = {}
    for name, matrix in (("v1", c @ g[1]), ("w1", c @ g[6])):
        paction[name] = [[(rho, old.gaussian(complex(matrix[beta, rho])))
                          for rho in range(32) if matrix[beta, rho]]
                         for beta in range(32)]
    out = defaultdict(lambda: [0, 0])
    cache = {2: {}, 3: {}}
    bindings = {PLAN, MANIFEST, HIGHEST, phase_path, Path(__file__),
                Path(archived.__file__), Path(filtered.__file__)}
    stats = []
    for index, ((axis, kind, k, branch), terms) in enumerate(sorted(grouped.items()), 1):
        if kind == "old":
            family = branch[:2] if branch.startswith("84") else branch
            exts = list(itertools.combinations(range(9), lowering.LENGTHS[family]))
            transform = {ext: old.vector_transport(ext, branch) for ext in exts}
        else:
            assert kind == "scalar" and k == 4 and branch in (0, 1)
            exts = [()]
            transform = {(): {branch: 1}}
        combined = [defaultdict(Fraction) for _ in exts]
        for label, weight in terms:
            if kind == "old":
                power = 2 if axis == "w1" else 3
                rows = archived.transport_rows(power, k, branch, label[3],
                                               cache[power], bindings)
            else:
                rows = [[[radical, active, value, 1]
                         for radical, active, value in high["basis"][label[2]]]]
            assert len(rows) == len(exts)
            for slot, row in enumerate(rows):
                for radical, active, num, den in row:
                    combined[slot][tuple(radical), tuple(active)] += weight * Fraction(num, den)
        records = [[[list(radical), list(active), val.numerator, val.denominator]
                    for (radical, active), val in sorted(row.items()) if val]
                   for row in combined]
        assert all(term[3] == 1 for row in records for term in row)
        source, bound, included = filtered.filtered_exact_source(
            records, exts, transform, spinor, allowed)
        hits = 0
        for (ext, mask), pair in source.items():
            for beta, momentum_row in enumerate(paction[axis]):
                for rho, pvalue in momentum_row:
                    bit = 1 << rho
                    if mask & bit:
                        continue
                    target = mask | bit
                    if target not in masks:
                        continue
                    sign = -1 if (mask & (bit - 1)).bit_count() & 1 else 1
                    product = archived.mul(pair, pvalue)
                    for a, alpha, action in actions[ext][beta]:
                        key = (a, alpha, target)
                        if key not in keys:
                            continue
                        re, im = archived.mul(product, action)
                        out[key][0] += sign * re
                        out[key][1] += sign * im
                        hits += 1
        stats.append([axis, kind, k, branch, len(terms), len(source), included, hits, bound])
        print("GROUP", index, len(grouped), axis, kind, k, branch,
              "source", len(source), "hits", hits, flush=True)
    values = []
    for row in plan["rows"]:
        re = im = 0
        for flat, wr, wi in row["covector"]:
            a, alpha = divmod(flat, 32)
            ar, ai = out[a, alpha, row["physical_mask"]]
            re += wr * ar - wi * ai
            im += wr * ai + wi * ar
        values.append([re, im])
    assert len(values) == 660
    old_defect = json.loads(OLD_DEFECT.read_text())
    assert old_defect["passed"] and old_defect["integer_scale_relative_to_literal_U2"] == scale
    old_payload = ROOT / old_defect["payload"]
    assert sha(old_payload) == old_defect["payload_sha256"]
    with gzip.open(old_payload, "rt") as handle:
        old_selected = {(a, alpha, mask): (re, im)
                        for a, alpha, mask, re, im in json.load(handle)["rows"]
                        if (a, alpha, mask) in keys}
    shared = [key for key in keys if sextic.selected(*key)]
    assert shared
    for key in shared:
        assert tuple(out[key]) == old_selected.get(key, (0, 0)), key
    bindings.update((OLD_DEFECT, old_payload))
    raw_values = [[*key, *out[key]] for key in sorted(keys) if any(out[key])]
    result = {"schema": "coupled-vector-320-t4-s3-frame-defect-v1",
              "passed": True, "integer_scale": scale,
              "raw_target_keys": len(keys), "nonzero_raw_target_keys": sum(any(v) for v in out.values()),
              "invariant_rows": len(values), "nonzero_invariant_rows": sum(any(v) for v in values),
              "invariant_row_values": values, "nonzero_raw_target_values": raw_values,
              "archived_selected_shared_cells_checked": len(shared),
              "group_stats": stats,
              "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in bindings},
              "boundary": "Complete invariant-frame evaluation of the original t4s3 defect, not a correction or fourth-order lift."}
    OUT.write_text(json.dumps(result, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT), result["nonzero_invariant_rows"])


if __name__ == "__main__":
    main()
