#!/usr/bin/env python3
"""Replay two central theta-eight selected-kernel relations from original transport."""
from __future__ import annotations

import gzip
import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import direct_splitting_fourform330_d1_320_theta4_image as source_api
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
KERNEL = BASE / "theta8_leading_selected_kernel_n180.json"
ROWS = BASE / "theta8_leading_selected_rows.json"
OUT = BASE / "theta8_leading_kernel_original_transport_independent_audit.json"
L_TARGETS = (516096, 1468416)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def cmul(x, y):
    return x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def bit_sign(mask, bit):
    return -1 if (mask & ((1 << bit) - 1)).bit_count() & 1 else 1


def pair_sign(mask, first, second):
    assert first < second
    return bit_sign(mask, first) * bit_sign(mask ^ (1 << first), second)


def main():
    kernel = json.loads(KERNEL.read_text())
    row_receipt = json.loads(ROWS.read_text())
    assert kernel["passed"] and row_receipt["passed"]
    selected_rows = [tuple(row) for row in row_receipt["rows"]]
    assert len(selected_rows) == 4000
    weights = []
    for witness in kernel["exact_scalar_positive_selected_kernel_witnesses"]:
        weights.append({(k, branch, copy): value for k, branch, copy, value in witness["coefficients"]})
    assert [len(item) for item in weights] == [49, 49]
    needed = defaultdict(list)
    for row_index, (a, alpha, target) in enumerate(selected_rows):
        for beta in range(32):
            if target & (1 << beta):
                continue
            source_mask = target | (1 << beta)
            needed[source_mask].append((row_index, a, alpha, beta, bit_sign(source_mask, beta)))

    g, c, h = scalar.frame()
    phase = json.loads((ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json").read_text())["abstract_spinor_phase_from_physical"]
    spinor = source_api.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual_gamma = [c @ matrix @ (-c) for matrix in gamma]
    projection_cache = {}
    four_cache = {}

    def action(form):
        if form not in projection_cache:
            four, raw = jet.matrices(gamma, c, metric, form)
            projected, _ = jet.project(raw, dual_gamma, metric)
            projection_cache[form] = projected
            four_cache[form] = four
        return projection_cache[form], four_cache[form]

    # The historical transport batches duplicate some leading batches exactly.
    # Use one canonical batch family per source irrep, never sum duplicates.
    source_pattern = (
        list(BASE.glob("theta8_leading_transport_k3_84_*.json"))
        + list(BASE.glob("theta8_leading_transport_k4_126_*.json"))
        + list(BASE.glob("theta8_transport_k4_36_*.json"))
        + list(BASE.glob("theta8_leading_transport_k5_84_*.json"))
    )
    response = [[Fraction(0), Fraction(0)] for _ in range(2 * len(selected_rows))]
    scalar_response = [[Fraction(0), Fraction(0)] for _ in range(4)]
    source_hits = 0
    selected_action_hits = 0
    scalar_action_hits = 0
    bindings = [KERNEL, ROWS]
    processed = set()
    mutation_control = None
    for receipt_path in sorted(set(source_pattern)):
        receipt = json.loads(receipt_path.read_text())
        if not receipt.get("passed") or "skipped_by_structural_support" in receipt:
            continue
        k, label = receipt["k"], receipt["label"]
        if k not in (3, 4, 5):
            continue
        branches = ("84p", "84n") if label == "84" else (label,)
        relevant = {(branch, local): (weights[0].get((k, branch, copy), 0),
                                      weights[1].get((k, branch, copy), 0))
                    for branch in branches for local, copy in enumerate(receipt["copies"])
                    if any(w.get((k, branch, copy), 0) for w in weights)}
        if not relevant:
            continue
        payload_path = ROOT / receipt["payload"]
        assert sha(payload_path) == receipt["payload_sha256"]
        with gzip.open(payload_path, "rt") as stream:
            payload = json.load(stream)["rows"]
        length = {"36": 2, "84": 3, "126": 4}[label]
        exts = list(itertools.combinations(range(9), length))
        assert len(payload) == len(exts)
        ext_index = {ext: index for index, ext in enumerate(exts)}
        for branch in branches:
            local_weights = {local: relevant[branch, local] for branch2, local in relevant if branch2 == branch}
            if not local_weights:
                continue
            transformed = {ext: source_api.vector_transport(ext, branch) for ext in exts}
            for ext in exts:
                paired, inverse_gram = source_api.inverse_form_metric(ext)
                forms = transformed[ext]
                for local, coefficients in local_weights.items():
                    copy = receipt["copies"][local]
                    processed.add((k, branch, copy))
                    for radical, active, numerator, denominator in payload[ext_index[paired]][local]:
                        mapped = [spinor[0][i] for i in radical] + [spinor[1][i] for i in active]
                        labels = [index for index, _ in mapped]
                        orientation = source_api.sign(labels)
                        assert orientation
                        mask = sum(1 << index for index in labels)
                        selected = needed.get(mask)
                        scalar_matches = []
                        for target_index, target in enumerate(L_TARGETS):
                            if mask & target == target and (mask ^ target).bit_count() == 2:
                                extra = mask ^ target
                                first = (extra & -extra).bit_length() - 1
                                second = (extra ^ (1 << first)).bit_length() - 1
                                scalar_matches.append((target_index, first, second, pair_sign(mask, first, second)))
                        if not selected and not scalar_matches:
                            continue
                        source_hits += 1
                        phase_pair = (orientation, 0)
                        for _, value in mapped:
                            phase_pair = cmul(phase_pair, value)
                        base = Fraction(inverse_gram * numerator, denominator)
                        for form, external in forms.items():
                            external_pair = source_api.gaussian(external)
                            source_pair = cmul(phase_pair, external_pair)
                            projected, four = action(form)
                            if selected:
                                for row_index, a, alpha, beta, sign in selected:
                                    coefficient = projected[a][alpha, beta]
                                    if not coefficient:
                                        continue
                                    action_pair = cmul(source_pair, source_api.gaussian(coefficient))
                                    for witness_index, weight in enumerate(coefficients):
                                        if not weight:
                                            continue
                                        for component in (0, 1):
                                            response[2 * row_index + witness_index][component] += base * sign * weight * action_pair[component]
                                    selected_action_hits += 1
                                    if mutation_control is None and (action_pair[0] or action_pair[1]):
                                        mutation_control = [k, branch, copy, list(ext), local, row_index, sign,
                                                            [action_pair[0], action_pair[1]]]
                            for target_index, first, second, sign in scalar_matches:
                                coefficient = four[first, second]
                                if not coefficient:
                                    continue
                                action_pair = cmul(source_pair, source_api.gaussian(coefficient))
                                for witness_index, weight in enumerate(coefficients):
                                    if not weight:
                                        continue
                                    for component in (0, 1):
                                        scalar_response[2 * witness_index + target_index][component] += base * sign * weight * action_pair[component]
                                scalar_action_hits += 1
        bindings.extend((receipt_path, payload_path))
        print(receipt_path.name, len(processed), source_hits, selected_action_hits, scalar_action_hits, flush=True)
    assert processed == set(weights[0]) | set(weights[1])
    assert mutation_control is not None
    assert all(pair == [0, 0] for pair in response)
    exact_scalar = []
    for witness_index, witness in enumerate(kernel["exact_scalar_positive_selected_kernel_witnesses"]):
        values = [scalar_response[2 * witness_index + target][0] for target in range(2)]
        assert all(scalar_response[2 * witness_index + target][1] == 0 for target in range(2))
        assert values == [Fraction(*item) for item in witness["scalar_coordinates"]]
        exact_scalar.append(values)
    determinant = exact_scalar[0][0] * exact_scalar[1][1] - exact_scalar[0][1] * exact_scalar[1][0]
    assert determinant == Fraction(*kernel["scalar_coordinate_determinant"])
    report = {
        "schema": "direct-splitting-fourform330-theta8-kernel-original-transport-independent-audit-v1",
        "passed": True,
        "source_columns_in_witness_union": len(processed),
        "original_transport_records_with_selected_or_scalar_preimage": source_hits,
        "selected_action_terms": selected_action_hits,
        "scalar_action_terms": scalar_action_hits,
        "both_witnesses_all_8000_selected_real_imag_rows_zero": True,
        "scalar_coordinates": [[str(value) for value in row] for row in exact_scalar],
        "scalar_determinant": str(determinant),
        "single_source_record_mutation_control": mutation_control,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        "scope": "Exact selected-row and two-coordinate scalar replay of both 49-term source combinations directly from original abstract transport payloads, using explicit projected-D and CΓ4 matrices. Full P320 d0 outside 4,000 central selected coordinates, outer radical sectors, and momentum lift remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
