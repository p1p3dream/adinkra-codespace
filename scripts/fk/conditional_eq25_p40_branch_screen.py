#!/usr/bin/env python3
"""Exact convention sensitivity screen for the conditional Eq25/P40 curl test.

This scans five binary index/sign placements. It is not a physical source
adapter and does not replace the missing three-form/gravitino extraction.
"""

from fractions import Fraction
from itertools import combinations, product as choices
import hashlib
import json

from eq40_nonzero_h_canary import (
    ROOT, LAYOUT, SOURCE, coefficient, metric, permutation, product,
)


INPUT = ROOT / "results/physical_curvature_antisymmetric_ddh_eq25_v2.json"
BASELINE = ROOT / "results/fk_eq40_20261031/conditional-eq25-p40-curl.json"
OUTPUT = ROOT / "results/fk_eq40_20261031/convention-branch-screen.json"
ZERO = (Fraction(0), Fraction(0))
THREE = tuple(combinations(range(11), 3))
FOUR = tuple(combinations(range(11), 4))


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def scale(a, q):
    return a[0] * q, a[1] * q


def multiply(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def inverse(a):
    denominator = a[0] * a[0] + a[1] * a[1]
    assert denominator
    return a[0] / denominator, -a[1] / denominator


def encode(a):
    return {"real": str(a[0]), "imaginary": str(a[1])}


def decoded(entry):
    return Fraction(*entry["real"]), Fraction(*entry["imaginary"])


def curl(form, momentum_axis, momentum_lower):
    out = {}
    for axes in FOUR:
        if momentum_axis not in axes:
            continue
        slot = axes.index(momentum_axis)
        val = form.get(axes[:slot] + axes[slot + 1:], ZERO)
        factor = (-1) ** slot * (metric(momentum_axis) if momentum_lower else 1)
        val = scale(val, factor)
        if val != ZERO:
            out[axes] = val
    return out


def main():
    assert hashlib.sha256(SOURCE.read_bytes()).hexdigest() == LAYOUT["sha256"]
    with SOURCE.open("rb") as stream:
        stream.seek(8 + 2 * 1024 * 8)
        gamma = [permutation(stream.read(1024)) for _ in range(11)]
        charge = permutation(stream.read(1024))
    source = json.loads(INPUT.read_text())
    baseline = json.loads(BASELINE.read_text())
    assert source["schema"] == "off11-antisymmetric-ddh-eq25-v2"
    assert source["gamma_trace_residual_cells"] == 0
    assert source["antisymmetric_perturbation_residual_cells"] == 0
    assert hashlib.sha256(INPUT.read_bytes()).hexdigest() == baseline["input_eq25_receipt_sha256"]
    assert baseline["schema"] == "fk-conditional-eq25-p40-curl-v1"

    frame = {entry["index"]: decoded(entry) for entry in source["full_frame_entries"]}
    assert len(frame) == source["full_frame_nonzero"] == 11
    masks = sorted(sum(1 << axis for axis in axes) for axes in THREE)
    left = {epsilon: {} for epsilon in (0, 16)}
    for entry in source["d_psi_three_entries"]:
        epsilon, form_index = divmod(entry["index"], 165)
        assert epsilon in left
        mask = masks[form_index]
        axes = tuple(axis for axis in range(11) if (mask >> axis) & 1)
        left[epsilon][axes] = decoded(entry)

    def gamma_pair(a, b, lower):
        assert a != b
        if a > b:
            a, b = b, a
            sign = -1
        else:
            sign = 1
        if lower:
            sign *= metric(a) * metric(b)
        return [(row, sign * value) for row, value in product(gamma[a], gamma[b])]

    def right_form(epsilon, gamma_lower, frame_lower, gamma_charge_order):
        def bilinear(a, b, vector):
            pair = gamma_pair(a, b, gamma_lower)
            matrix = (product(charge, pair) if gamma_charge_order == "C_Gamma"
                      else product(pair, charge))
            val = ZERO
            for spinor in range(32):
                factor = coefficient(matrix, epsilon, spinor)
                if frame_lower:
                    factor *= metric(vector)
                val = add(val, scale(frame.get(vector * 32 + spinor, ZERO), factor))
            return val

        return {
            (a, b, c): add(add(bilinear(a, b, c), bilinear(b, c, a)), bilinear(c, a, b))
            for a, b, c in THREE
        }

    def left_form(epsilon, p40_lower_from_upper):
        return {
            axes: scale(value, metric(axes[0]) * metric(axes[1]) * metric(axes[2])
                        if p40_lower_from_upper else 1)
            for axes, value in left[epsilon].items()
        }

    records = []
    for gamma_lower, frame_lower, p40_lower, momentum_lower, reversed_charge_order in choices((False, True), repeat=5):
        order = "Gamma_C" if reversed_charge_order else "C_Gamma"
        L0 = curl(left_form(0, p40_lower), 0, momentum_lower)
        R0 = curl(right_form(0, gamma_lower, frame_lower, order), 0, momentum_lower)
        pivot = (0, 1, 2, 3)
        assert L0.get(pivot, ZERO) != ZERO and R0.get(pivot, ZERO) != ZERO
        calibrated_c = multiply(R0[pivot], inverse(L0[pivot]))
        cases = []
        for momentum_axis in (0, 2):
            for epsilon in (0, 16):
                L = curl(left_form(epsilon, p40_lower), momentum_axis, momentum_lower)
                R = curl(right_form(epsilon, gamma_lower, frame_lower, order), momentum_axis, momentum_lower)
                residual = {
                    axes: add(R.get(axes, ZERO), scale(multiply(calibrated_c, L.get(axes, ZERO)), -1))
                    for axes in FOUR
                }
                residual = {axes: value for axes, value in residual.items() if value != ZERO}
                first = min(residual) if residual else None
                cases.append({
                    "momentum_axis": momentum_axis,
                    "epsilon_spinor": epsilon,
                    "checked_fourform_cells": 330,
                    "residual_nonzero": len(residual),
                    "first_residual": None if first is None else {
                        "axes": list(first), "value": encode(residual[first]),
                    },
                })
        records.append({
            "gamma_pair_lower": gamma_lower,
            "frame_vector_lower": frame_lower,
            "p40_threeform_lower_from_upper": p40_lower,
            "momentum_covector_lower": momentum_lower,
            "bilinear_order": order,
            "calibrated_c": encode(calibrated_c),
            "cases": cases,
        })

    assert len(records) == 32
    assert all([case["residual_nonzero"] for case in row["cases"]] == [0, 0, 3, 1]
               for row in records), "mutation/control: every screened branch must fail the e2 holdout"
    canonical = next(row for row in records if row["gamma_pair_lower"] and not row["frame_vector_lower"]
                     and not row["p40_threeform_lower_from_upper"] and not row["momentum_covector_lower"]
                     and row["bilinear_order"] == "C_Gamma")
    assert canonical["calibrated_c"] == baseline["calibrated_c"]
    for observed, expected in zip(canonical["cases"], baseline["cases"]):
        assert observed["residual_nonzero"] == expected["residual_nonzero"]
        if expected["first_residual"]:
            assert observed["first_residual"]["axes"] == expected["first_residual"]["axes"]
            assert observed["first_residual"]["value"] == expected["first_residual"]["right_minus_c_left"]
    # Freeze the canonical calibration, then mutate one P40 coefficient.
    # A genuine comparison must fail rather than silently re-fit the scale.
    mutated = dict(left[0])
    mutated[(1, 2, 3)] = add(mutated[(1, 2, 3)], (Fraction(1), Fraction(0)))
    mutation_pivot = curl(mutated, 0, False)[(0, 1, 2, 3)]
    canonical_c = (Fraction(canonical["calibrated_c"]["real"]),
                   Fraction(canonical["calibrated_c"]["imaginary"]))
    canonical_right_pivot = curl(right_form(0, True, False, "C_Gamma"), 0, False)[(0, 1, 2, 3)]
    mutation_residual = add(canonical_right_pivot, scale(multiply(canonical_c, mutation_pivot), -1))
    assert mutation_residual != ZERO

    receipt = {
        "schema": "fk-conditional-eq25-p40-five-switch-screen-v1",
        "scope": "Five binary placement/sign branches of the joint A3=c*P40 and psi=Eq25-frame zero-section hypothesis only",
        "clifford_payload_sha256": LAYOUT["sha256"],
        "input_eq25_receipt_sha256": hashlib.sha256(INPUT.read_bytes()).hexdigest(),
        "baseline_receipt_sha256": hashlib.sha256(BASELINE.read_bytes()).hexdigest(),
        "switches": ["gamma_pair_lower", "frame_vector_lower", "p40_threeform_lower_from_upper", "momentum_covector_lower", "bilinear_order_C_Gamma_or_Gamma_C"],
        "branch_count": len(records),
        "branches_passing_both_momenta": 0,
        "canonical_baseline_reproduced": True,
        "changed_p40_pivot_detected": True,
        "changed_p40_pivot_residual_fixed_scale": encode(mutation_residual),
        "records": records,
    }
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(OUTPUT)
    print("branches", len(records), "passing_both", 0)
    print("receipt_sha256", hashlib.sha256(OUTPUT.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
