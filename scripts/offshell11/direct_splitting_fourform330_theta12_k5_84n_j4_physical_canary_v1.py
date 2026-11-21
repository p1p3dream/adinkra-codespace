#!/usr/bin/env python3
"""Nonconsecutive k5/84n copy7 direct physical j4/type16 D0 cell."""

from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta4_image as bridge
import direct_splitting_fourform330_d1_320_theta11_residual_probe as probe
import direct_splitting_fourform330_scalar_gate as scalar
import direct_splitting_fourform330_theta12_physical_columns_independent_audit as physical
import vector_grade14_transverse_scalar_coordinate_charge_dual as charge


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PHASE = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json"
OUT = BASE / "theta12_k5_84n_copy7_j4_16_physical_independent_canary_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    high_path = BASE / "theta12_source_highest_fast_k5_84.json"
    pair_path = BASE / "theta11_pair_j4_16.json"
    W_path = BASE / "theta9_w320_physical_highest.json"
    adj_path = BASE / "theta12_adjoint_k5_84n_j4_16.json"
    high, pair, W, adj = [json.loads(path.read_text()) for path in (high_path, pair_path, W_path, adj_path)]
    assert all(item["passed"] for item in (high, pair, W, adj))
    copy = 7
    target_row = 18
    assert len(high["basis"]) == 47
    assert len(pair["exterior_pivot_rows"]) == 18
    target_mask = pair["exterior_pivot_rows"][0]["physical_mask"]

    g, c, h = scalar.frame()
    phase = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    spinor_maps = bridge.spinor_maps(g, c, phase, charge.charge_dual())
    metric = np.diag([1, -1] + [1] * 9)
    B = np.kron(metric, -c)
    selected = W["blocks"]["16"]["selected_independent_seed_indices"]
    assert len(selected) == 4
    source_basis_index = selected[1]
    physical_vector = np.zeros(352, dtype=complex)
    for a, alpha, re, im in W["blocks"]["16"]["projected_basis_sparse"][source_basis_index]:
        physical_vector[a * 32 + alpha] = complex(re, im)
    covector = [(i, physical.gaussian(z)) for i, z in enumerate(physical_vector @ B) if z]
    assert covector

    _, inverse_action = probe.action_tables()
    query = defaultdict(lambda: (0, 0))
    for flat, left in covector:
        a, alpha = divmod(flat, 32)
        for beta in range(32):
            if target_mask & (1 << beta):
                continue
            source_mask = target_mask | (1 << beta)
            wedge_sign = -1 if (source_mask & ((1 << beta) - 1)).bit_count() & 1 else 1
            for form, ar, ai in inverse_action[a, alpha, beta]:
                value = physical.mul(left, (ar, ai))
                value = (wedge_sign * value[0], wedge_sign * value[1])
                old = query[form, source_mask]
                query[form, source_mask] = (old[0] + value[0], old[1] + value[1])
    query = {key: value for key, value in query.items() if value != (0, 0)}
    assert query

    _, transported = lowering.transport("84", [{"radical_degree": 5, "copy": copy, "seed": high["basis"][copy]}])
    external, nonself = physical.external_rows("84", "84n")
    total = [Fraction(0), Fraction(0)]
    records = matched_masks = hits = 0
    first_hit = None
    for external_id, copies in enumerate(transported):
        for radical, active, numerator, denominator in copies[0]:
            records += 1
            mapped = [spinor_maps[0][i] for i in radical] + [spinor_maps[1][i] for i in active]
            labels = [i for i, _ in mapped]
            orientation = physical.orient(labels)
            assert orientation
            spinor_phase = (orientation, 0)
            for _, value in mapped:
                spinor_phase = physical.mul(spinor_phase, value)
            source_mask = sum(1 << i for i in labels)
            if not any((form, source_mask) in query for form, _ in external[external_id]):
                continue
            matched_masks += 1
            for form, form_phase in external[external_id]:
                action = query.get((form, source_mask))
                if action is None:
                    continue
                re, im = physical.mul(physical.mul(spinor_phase, form_phase), action)
                total[0] += Fraction(numerator * re, denominator)
                total[1] += Fraction(numerator * im, denominator)
                hits += 1
                if first_hit is None and (re or im):
                    first_hit = [external_id, form, source_mask, numerator, denominator, re, im]

    expected = [Fraction(*x) for x in adj["projected_d0_values_rational_pairs"][copy][target_row]]
    assert total == expected == [Fraction(-98208), Fraction(0)]
    assert records > 0 and matched_masks > 0 and hits > 0 and first_hit is not None
    bindings = {str(path.relative_to(ROOT)): sha(path) for path in (high_path, pair_path, W_path, adj_path, PHASE, probe.ACTIONS)}
    report = {
        "schema": "theta12_k5_84n_copy7_j4_16_physical_independent_canary_v1",
        "passed": True,
        "scope": "Independent original highest-to-physical lowering, nonself Hodge-paired 84n external four-form, R/J spinor bridge, projected D0 gamma action and W320 invariant covector for nonconsecutive k5/84n copy7 on j4/type16 coordinate18. One physical cell and unit-record mutation canary, not all k5 columns.",
        "source_copy": copy,
        "target_coordinate": target_row,
        "value": [[x.numerator, x.denominator] for x in total],
        "transport_records": records,
        "matched_masks": matched_masks,
        "action_hits": hits,
        "nonself_hodge_pairs": nonself,
        "first_hit_unit_mutation_delta": first_hit,
        "input_sha256": bindings,
    }
    assert not OUT.exists(), OUT
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), records, hits, total)


if __name__ == "__main__":
    main()
