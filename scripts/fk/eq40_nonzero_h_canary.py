#!/usr/bin/env python3
"""Exact conditional Eq. (40) Psi[3] to dA canary on nonzero H-hat."""

from fractions import Fraction
from itertools import combinations
from pathlib import Path
import hashlib
import json


ROOT = Path(__file__).resolve().parents[2]
LAYOUT = json.loads((ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json").read_text())["formats"]["H1760MJ1"]
SOURCE = ROOT / LAYOUT["path"]
OUT = ROOT / "results/fk_eq40_20261031/receipt.json"
VECTOR = 11
SPINOR = 32


def permutation(raw):
    assert len(raw) == 1024
    action = []
    for col in range(SPINOR):
        entries = [(row, int.from_bytes(raw[row * SPINOR + col:row * SPINOR + col + 1], "little", signed=True))
                   for row in range(SPINOR) if raw[row * SPINOR + col]]
        assert len(entries) == 1 and abs(entries[0][1]) == 1
        action.append(entries[0])
    assert sorted(row for row, _ in action) == list(range(SPINOR))
    return action


def product(left, right):
    return [(left[row][0], left[row][1] * sign) for row, sign in right]


def metric(axis):
    return -1 if axis == 0 else 1


def pair_gamma(gamma, charge, a, b):
    assert a < b
    # Source code's raised gamma is Gamma_[ab] C in this real normalization.
    left = [(row, sign * metric(a)) for row, sign in gamma[a]]
    right = [(row, sign * metric(b)) for row, sign in gamma[b]]
    return product(product(left, right), charge)


def coefficient(action, row, col):
    target, sign = action[col]
    return sign if target == row else 0


def main():
    source_bytes = SOURCE.read_bytes()
    assert len(source_bytes) == LAYOUT["expected_bytes"]
    assert hashlib.sha256(source_bytes).hexdigest() == LAYOUT["sha256"]
    with SOURCE.open("rb") as stream:
        stream.seek(8 + 2 * 1024 * 8)
        gamma = [permutation(stream.read(1024)) for _ in range(VECTOR)]
        charge = permutation(stream.read(1024))
    assert product(charge, charge) == [(i, -1) for i in range(SPINOR)]
    for a in range(VECTOR):
        assert product(gamma[a], gamma[a]) == [(i, metric(a)) for i in range(SPINOR)]
        for b in range(a):
            ab = product(gamma[a], gamma[b])
            ba = product(gamma[b], gamma[a])
            assert all(ab[col] == (ba[col][0], -ba[col][1]) for col in range(SPINOR))

    # Fix H_1^0 = theta_gamma and H_0 = -Gamma^0 Gamma^1 H_1.
    # This is a nonzero gamma-traceless H-hat source, not an arbitrary jet.
    h_spinor = 0
    spatial_vector = 1
    h0_spinor, h0_sign = product(gamma[0], gamma[spatial_vector])[h_spinor]
    h = {(spatial_vector, h_spinor): 1, (0, h0_spinor): -h0_sign}
    for out in range(SPINOR):
        trace = sum(metric(axis) * coefficient(gamma[axis], out, spinor) * value
                    for (axis, spinor), value in h.items())
        assert trace == 0
    wrong_h = dict(h)
    wrong_h[(0, h0_spinor)] *= -1
    wrong_trace_cells = sum(
        sum(metric(axis) * coefficient(gamma[axis], out, spinor) * value
            for (axis, spinor), value in wrong_h.items()) != 0
        for out in range(SPINOR)
    )
    assert wrong_trace_cells > 0

    # Pick the unique derivative spinor that makes Gamma_[23] C act on H_1^0.
    derivative, pivot_sign = pair_gamma(gamma, charge, 2, 3)[h_spinor]
    assert pivot_sign in (-1, 1)

    def raw(a, b, c):
        action = pair_gamma(gamma, charge, a, b)
        return sum(coefficient(action, derivative, spinor) * value
                   for (vector, spinor), value in h.items() if vector == c)

    psi = {}
    for a, b, c in combinations(range(VECTOR), 3):
        value = Fraction(metric(c) * raw(a, b, c)
                         - metric(b) * raw(a, c, b)
                         + metric(a) * raw(b, c, a), 48)
        if value:
            psi[(a, b, c)] = value
    assert psi[(1, 2, 3)] == Fraction(pivot_sign, 48)

    # p=e0, dA=4 p_[a A_bcd] with unweighted wedge convention.
    four = {}
    for axes in combinations(range(VECTOR), 4):
        value = sum(((-1) ** slot) * (axis == 0) * psi.get(axes[:slot] + axes[slot + 1:], Fraction(0))
                    for slot, axis in enumerate(axes))
        if value:
            four[axes] = value
    assert four[(0, 1, 2, 3)] == Fraction(pivot_sign, 48)
    assert four[(0, 1, 2, 3)] * 2 == Fraction(pivot_sign, 24)
    assert four[(0, 1, 2, 3)] * 2 != four[(0, 1, 2, 3)]
    assert all(axes[0] == 0 for axes in four)
    # dF=0 coefficientwise for all 462 five-form components at p=e0.
    bianchi = [sum(((-1) ** slot) * (axis == 0) * four.get(axes[:slot] + axes[slot + 1:], Fraction(0))
                   for slot, axis in enumerate(axes))
               for axes in combinations(range(VECTOR), 5)]
    assert len(bianchi) == 462 and not any(bianchi)

    # Independent gauge control at p=e0+e2 and Lambda_13=1.
    p = {0: 1, 2: 1}
    gauge = {(1, 3): 1}
    def gauge_a(a, b, c, wrong_middle=False):
        return (p.get(a, 0) * gauge.get((b, c), 0)
                + (1 if wrong_middle else -1) * p.get(b, 0) * gauge.get((a, c), 0)
                + p.get(c, 0) * gauge.get((a, b), 0))
    gauge_f = sum(((-1) ** slot) * p.get(axis, 0) * gauge_a(*(0, 1, 2, 3)[:slot], *(0, 1, 2, 3)[slot + 1:])
                  for slot, axis in enumerate((0, 1, 2, 3)))
    wrong_gauge_f = sum(((-1) ** slot) * p.get(axis, 0) * gauge_a(*(0, 1, 2, 3)[:slot], *(0, 1, 2, 3)[slot + 1:], wrong_middle=True)
                        for slot, axis in enumerate((0, 1, 2, 3)))
    assert gauge_f == 0 and wrong_gauge_f == 2

    receipt = {
        "schema": "fk-eq40-nonzero-h-canary-v1",
        "source": "hep-th/0101037v4 Eqs. (39)-(40), conditional Psi_[3] conventional projection",
        "clifford_payload_sha256": LAYOUT["sha256"],
        "h_hat_nonzero_entries": [{"vector": a, "spinor": b, "coefficient": value} for (a,b),value in sorted(h.items())],
        "h_hat_gamma_trace_zero": True,
        "wrong_time_component_sign_gamma_trace_nonzero_cells": wrong_trace_cells,
        "derivative_spinor": derivative,
        "first_jet": "D_derivative H = pinned H_hat components",
        "momentum": "e0",
        "psi_three_nonzero_terms": len(psi),
        "candidate_fourform_nonzero_terms": len(four),
        "candidate_potential_witness": {"axes": [1,2,3], "numerator": pivot_sign, "denominator": 48},
        "candidate_fourform_witness": {"axes": [0,1,2,3], "numerator": pivot_sign, "denominator": 48},
        "wrong_eq40_scale_fourform_witness": {"axes": [0,1,2,3], "numerator": pivot_sign, "denominator": 24},
        "fiveform_bianchi_cells": len(bianchi),
        "fiveform_bianchi_nonzero": 0,
        "gauge_control": {"momentum": "e0+e2", "lambda_axes": [1,3], "d_of_correct_gauge": gauge_f, "d_of_wrong_middle_sign": wrong_gauge_f},
        "physical_A3_identified": False,
        "boundary": "Exact conditional Eq40 three-form and exterior-curvature canary only. No source authority identifies Psi_[3] with the physical A3 or fixes relative normalization to the metric/gravitino. Not a complete F/K or physical irreducibility result."
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(receipt, sort_keys=True, indent=2) + "\n")
    print(json.dumps(receipt, sort_keys=True, indent=2))
    print("receipt_sha256", hashlib.sha256(OUT.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
