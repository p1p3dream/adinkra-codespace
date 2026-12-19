#!/usr/bin/env python3
"""Exact full-PBW h14 row2452 to5259 on all seventeen source blocks."""

import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade14_h8_q1_dual_target_probe import allowed_masks
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import formal_source, transform
from p06_grade10_full38_post_h4_intersection import nullspace, rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = BASE / "actual-image-curvature-fourform-grade10-full38-source-manifest.json"
INVENTORY = BASE / "actual-image-curvature-fourform-grade10-h14-actual-source-jets-on-h12-kernel-v1.json"
SELECTED = BASE / "actual-image-curvature-fourform-grade10-h10-row1-3-h12-joint-selected-binder-v1.json"
SOURCE = BASE / "actual-image-curvature-fourform-grade10-full38-stream-rank.json"
LINE = BASE / "actual-image-curvature-fourform-grade10-h12-h14-common-jet-kernel-image-v1.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = BASE / "actual-image-curvature-fourform-grade10-h14-full17-row2452-5259-dual-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    manifest, inventory, selected, source, line = [json.loads(p.read_text()) for p in
                                                  (MANIFEST, INVENTORY, SELECTED, SOURCE, LINE)]
    assert all(x["passed"] for x in (manifest, inventory, selected, source, line))
    blocks = inventory["active_h14_sources"]
    assert len(blocks) == 17
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    inverse = {state: index for index, state in enumerate(states)}
    output = 5259
    output_index = inverse[output]
    reverse = []
    for k, state in enumerate(states):
        j = output_index - starts[k]
        if not 0 <= j < sizes[k]:
            continue
        raw = matrix[offsets[k] + j]
        assert raw % 256 == 0
        value = raw // 256 + (660 if k == output_index else 0)
        # For output three, archived raw diagonal -80 shifts to 580.
        if value:
            reverse.append((state, value))
    assert reverse == [(924, 27), (966, 9), (1434, -9), (1446, -9), (1686, 18), (2364, -45), (2394, -9), (2457, -18), (2469, -9), (2499, 9), (2646, 45), (2709, 27), (3126, 9), (3219, -9), (5259, 660), (8526, -9), (8589, -9), (9246, 9), (9351, 9), (10269, 9), (10311, 63), (16686, 63), (16779, -9), (16926, -9), (17031, 9), (18459, -9), (18471, -9), (33054, 18), (34839, -18)]
    q = right_q.right_charge_input(2452)
    assert q == {35220: 1}
    gamma_blob = GAMMA.read_bytes()
    assert gamma_blob[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gamma_blob, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    c = gamma[0] @ (gamma[1] + gamma[6])
    local = []
    for mat in (np.eye(32, dtype=np.int64) + c,
                np.eye(32, dtype=np.int64) - c):
        local.append([(int(mat[i, i]), int(mat[16 + i, i]),
                       int(mat[i, 16 + i]), int(mat[16 + i, 16 + i]))
                      for i in range(16)])
    duals = {}
    full = [0] * 38
    entries = []
    for block in blocks:
        index, n = block["source_index"], block["radical_degree"]
        item = manifest["ordered_columns"][index]
        degree = item["formal_degree"]
        key = (degree, n)
        if key not in duals:
            unit = defaultdict(int)
            for initial, qfactor in q.items():
                for middle, ffactor in reverse:
                    for mask in allowed_masks(initial, middle, degree):
                        factor, target = fock.direct_term_action(mask, initial)
                        if factor:
                            assert target == middle
                            unit[mask] += qfactor * ffactor * factor
            unit = {mask: value for mask, value in unit.items() if value}
            split = transform(unit, local[0], n) if unit else {}
            duals[key] = transform(split, local[1]) if split else {}
        formal = formal_source(item)
        numerator = sum(value * duals[key].get(mask, 0)
                        for mask, value in formal.items())
        divisor = 1 << (degree // 2 + 1)
        assert numerator % divisor == 0
        full[index] = numerator // divisor
        entries.append({"index": index, "name": item["name"], "formal_degree": degree,
                        "radical_degree": n, "formal_support": len(formal),
                        "dual_support": len(duals[key]), "raw_target_value": full[index]})
        print(index, full[index], flush=True)
    branches = {}
    for sign in ("plus", "minus"):
        basis = [[Fraction(x) for x in v]
                 for v in selected["branches"][sign]["remaining_source_basis"]]
        assert len(basis) == 13 and rank(basis, 38) == 13
        projected = [sum(full[i] * v[i] for i in range(38)) for v in basis]
        image = [[sum(Fraction(w["row"][i]) * v[i] for i in range(38)) for v in basis]
                 for w in source["branches"][sign]["image_witnesses"]]
        assert rank(image, 13) == 3
        kernel = nullspace([projected], 13)
        image_on_kernel = [[sum(row[j] * vector[j] for j in range(13)) for vector in kernel]
                           for row in image]
        line_response = sum(full[i] * line["branches"][sign]["primitive_full38_source_line"][i]
                            for i in range(38))
        assert line_response == 0
        branches[sign] = {"raw_row_rank_on_selected13": rank([projected], 13),
                          "raw_row_projection_on_selected13": [str(x) for x in projected],
                          "nonnull_fhat_rank_on_raw_row_kernel": rank(image_on_kernel, len(kernel)),
                          "common_jet_kernel_line_response": line_response}
    report = {"schema": "p06-grade10-h14-full17-row2452-5259-dual-v1", "passed": True,
              "unit_input_output": [2452, 5259], "right_q": sorted(q.items()),
              "full_fhat_reverse": reverse, "source_rows": entries,
              "full38_raw_target_row": full, "branches": branches,
              "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in
                               (MANIFEST, INVENTORY, SELECTED, SOURCE, LINE, GAMMA, fock.PBW)},
              "scope": "Full unfiltered PBW h14 raw target row2452 to5259 on all17 possible source blocks, projected to the provisional joint selected13D kernel and its normalized-nonnull image. The old h12/h14 source-jet-zero line has zero response. Complete ambient h13 correction and independent row replay remain open. No selector dimension or image reduction is inferred."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
