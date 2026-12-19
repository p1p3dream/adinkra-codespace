#!/usr/bin/env python3
"""Exact conditional P40/Eq25 component-curl comparison on one DDH perturbation."""

from fractions import Fraction
from itertools import combinations
import hashlib
import json

from eq40_nonzero_h_canary import (
    ROOT, LAYOUT, SOURCE, coefficient, metric, pair_gamma, permutation, product,
)

INPUT = ROOT / "results/physical_curvature_antisymmetric_ddh_eq25_v2.json"
OUTPUT = ROOT / "results/fk_eq40_20261031/conditional-eq25-p40-curl.json"
QI_ZERO = (Fraction(0), Fraction(0))


def add(left, right):
    return (left[0] + right[0], left[1] + right[1])


def scale(value, coefficient):
    return (value[0] * coefficient, value[1] * coefficient)


def encode(value):
    return {"real": str(value[0]), "imaginary": str(value[1])}


def curl(form, momentum):
    result = {}
    for axes in combinations(range(11), 4):
        value = QI_ZERO
        for slot, axis in enumerate(axes):
            if axis == momentum:
                value = add(value, scale(form.get(axes[:slot] + axes[slot + 1:], QI_ZERO), (-1) ** slot))
        if value != QI_ZERO:
            result[axes] = value
    return result


def main():
    assert hashlib.sha256(SOURCE.read_bytes()).hexdigest() == LAYOUT["sha256"]
    with SOURCE.open("rb") as stream:
        stream.seek(8 + 2 * 1024 * 8)
        gamma = [permutation(stream.read(1024)) for _ in range(11)]
        charge = permutation(stream.read(1024))
    input_receipt = json.loads(INPUT.read_text())
    assert input_receipt["schema"] == "off11-antisymmetric-ddh-eq25-v2"
    assert input_receipt["gamma_trace_residual_cells"] == 0
    assert input_receipt["antisymmetric_perturbation_residual_cells"] == 0
    assert [(x["outer"], x["inner"], x["residual_cells"])
            for x in input_receipt["slice_gamma_trace_residuals"]] == [(0, 16, 0), (16, 0, 0)]
    expected_input = {
        0 * 32 * 32 * 11 + 16 * 32 * 11 + 0 * 11 + 0: 1,
        0 * 32 * 32 * 11 + 16 * 32 * 11 + 0 * 11 + 1: 1,
        16 * 32 * 32 * 11 + 0 * 32 * 11 + 0 * 11 + 0: -1,
        16 * 32 * 32 * 11 + 0 * 32 * 11 + 0 * 11 + 1: -1,
    }
    assert {x["index"]: Fraction(*x["real"]) for x in input_receipt["input_terms"]} == expected_input
    frame = {entry["index"]: (Fraction(*entry["real"]), Fraction(*entry["imaginary"]))
             for entry in input_receipt["full_frame_entries"]}
    assert len(frame) == input_receipt["full_frame_nonzero"] == 11
    h = {(0, 0): 1, (1, 0): 1}  # (vector, spinor)
    assert all(sum(metric(v) * coefficient(gamma[v], out, spinor) * value
                   for (v, spinor), value in h.items()) == 0 for out in range(32))

    def p40_dpsi(epsilon, a, b, c):
        if epsilon == 0:
            inner, sign = 16, 1
        elif epsilon == 16:
            inner, sign = 0, -1
        else:
            return Fraction(0)
        def raw(x, y, vector):
            action = pair_gamma(gamma, charge, x, y)
            return sign * sum(coefficient(action, inner, spinor) * value
                              for (v, spinor), value in h.items() if v == vector)
        return Fraction(metric(c) * raw(a, b, c)
                        - metric(b) * raw(a, c, b)
                        + metric(a) * raw(b, c, a), 48)

    def lower_gamma_pair(a, b):
        if a < b:
            action = product(gamma[a], gamma[b])
            sign = metric(a) * metric(b)
        else:
            action = product(gamma[b], gamma[a])
            sign = -metric(a) * metric(b)
        return [(row, sign * entry_sign) for row, entry_sign in action]

    def bilinear(epsilon, a, b, vector):
        # epsilon-bar = epsilon^T C_I; Gamma_ab = Gamma_[a Gamma_b]
        # with lower vector gamma matrices. This branch is explicit, not
        # identified with a source-imposed physical real structure.
        action = product(charge, lower_gamma_pair(a, b))
        result = QI_ZERO
        for spinor in range(32):
            value = frame.get(vector * 32 + spinor, QI_ZERO)
            result = add(result, scale(value, coefficient(action, epsilon, spinor)))
        return result

    def susy_a(epsilon, a, b, c):
        # 3 epsilon-bar Gamma_[ab psi_c] in weighted brackets is cyclic sum.
        return add(add(bilinear(epsilon, a, b, c),
                       bilinear(epsilon, b, c, a)),
                   bilinear(epsilon, c, a, b))

    left_potential = {}
    right_potential = {}
    for epsilon in (0, 16):
        left_potential[epsilon] = {
            axes: (p40_dpsi(epsilon, *axes), Fraction(0))
            for axes in combinations(range(11), 3)
            if p40_dpsi(epsilon, *axes)
        }
        right_potential[epsilon] = {
            axes: susy_a(epsilon, *axes)
            for axes in combinations(range(11), 3)
            if susy_a(epsilon, *axes) != QI_ZERO
        }
    assert left_potential[0][(1, 2, 3)] == (Fraction(1, 48), Fraction(0))
    masks = sorted(sum(1 << axis for axis in axes) for axes in combinations(range(11), 3))
    rust_p40 = {entry["index"]: (Fraction(*entry["real"]), Fraction(*entry["imaginary"]))
                for entry in input_receipt["d_psi_three_entries"]}
    for epsilon in (0, 16):
        for axes in combinations(range(11), 3):
            form_index = masks.index(sum(1 << axis for axis in axes))
            assert left_potential[epsilon].get(axes, QI_ZERO) == rust_p40.get(epsilon * 165 + form_index, QI_ZERO)

    cases = []
    calibrated_scale = None
    for momentum in (0, 2):
        for epsilon in (0, 16):
            left = curl(left_potential[epsilon], momentum)
            right = curl(right_potential[epsilon], momentum)
            assert len(list(combinations(range(11), 4))) == 330
            if (momentum, epsilon) == (0, 0):
                pivot = (0, 1, 2, 3)
                assert left[pivot] != QI_ZERO and right[pivot] != QI_ZERO
                assert left[pivot][1] == 0
                calibrated_scale = scale(right[pivot], 1 / left[pivot][0])
            residual = {}
            for axes in combinations(range(11), 4):
                candidate = add(right.get(axes, QI_ZERO),
                                scale((left.get(axes, QI_ZERO)[0] * calibrated_scale[0],
                                       left.get(axes, QI_ZERO)[0] * calibrated_scale[1]), -1))
                if candidate != QI_ZERO:
                    residual[axes] = candidate
            cases.append({
                "momentum_axis": momentum,
                "epsilon_spinor": epsilon,
                "checked_fourform_cells": 330,
                "left_nonzero": len(left),
                "right_nonzero": len(right),
                "residual_nonzero": len(residual),
                "first_residual": None if not residual else {
                    "axes": list(min(residual)),
                    "left": encode(left.get(min(residual), QI_ZERO)),
                    "right": encode(right.get(min(residual), QI_ZERO)),
                    "right_minus_c_left": encode(residual[min(residual)]),
                },
            })
    assert calibrated_scale is not None
    assert cases[0]["residual_nonzero"] == 0
    assert any(case["residual_nonzero"] > 0 for case in cases[2:])
    receipt = {
        "schema": "fk-conditional-eq25-p40-curl-v1",
        "boundary": "Joint hypothesis A3=c*P40 and physical psi=Eq25 frame on the tested scalar-zero, p2-gauge-zero section only. A mismatch excludes this joint branch, not a general physical bridge.",
        "input_eq25_receipt_sha256": hashlib.sha256(INPUT.read_bytes()).hexdigest(),
        "clifford_payload_sha256": LAYOUT["sha256"],
        "fourier_p": "formal p_axis=1; no Fourier i is inserted; a common Fourier phase is absorbable into c",
        "epsilon": "basis row e_0 or e_16, bar epsilon=epsilon^T C_I",
        "gamma_pair": "Gamma_ab=Gamma_[a Gamma_b] using lower vector gamma_a=eta_aa Gamma^a",
        "antisymmetrization": "weighted 3 epsilon-bar Gamma_[ab psi_c]=cyclic sum; d=p wedge with ordered unit-weight signs",
        "hypotheses": ["A3=c*P40", "psi=Eq25 fermionic frame", "D Psi scale=0", "p2 derivative Lorentz gauge=0"],
        "calibration_pivot": [0, 1, 2, 3],
        "calibrated_c": encode(calibrated_scale),
        "cases": cases,
        "conditional_joint_hypothesis_survives_both_momenta": False,
    }
    OUTPUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(OUTPUT)
    print(json.dumps({"c": receipt["calibrated_c"], "cases": cases}, indent=2))


if __name__ == "__main__":
    main()
