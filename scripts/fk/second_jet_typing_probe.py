#!/usr/bin/env python3
"""Exact free antisymmetric DDH typing probe, not a physical A3 test."""

from fractions import Fraction
from itertools import combinations
from pathlib import Path
import hashlib
import json

from eq40_nonzero_h_canary import ROOT, LAYOUT, SOURCE, permutation, product, metric, pair_gamma, coefficient


OUT = ROOT / "results/fk_eq40_20261031/second-jet-typing.json"


def main():
    raw = SOURCE.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == LAYOUT["sha256"]
    with SOURCE.open("rb") as stream:
        stream.seek(8 + 2 * 1024 * 8)
        gamma = [permutation(stream.read(1024)) for _ in range(11)]
        charge = permutation(stream.read(1024))

    h0_spinor, h0_sign = product(gamma[0], gamma[1])[0]
    h = {(1, 0): 1, (0, h0_spinor): -h0_sign}
    for output in range(32):
        assert sum(metric(v) * coefficient(gamma[v], output, spinor) * value
                   for (v, spinor), value in h.items()) == 0

    inner, sign = pair_gamma(gamma, charge, 2, 3)[0]
    outer = 0
    assert inner != outer
    b = product(charge, gamma[0])
    assert all(coefficient(b, a, d) == coefficient(b, d, a)
               for a in range(32) for d in range(32))

    # A compatible base DDH exists: S_ab=(i/2)(C Gamma^0)_ab H.
    # Add T_(outer,inner)=H and T_(inner,outer)=-H. This is a free
    # antisymmetric jet direction, preserving the frozen {D,D} equation.
    perturbation = {(outer, inner, v, spinor): value
                    for (v, spinor), value in h.items()}
    perturbation.update({(inner, outer, v, spinor): -value
                         for (v, spinor), value in h.items()})
    assert all(perturbation.get((a, d, v, s), 0)
               + perturbation.get((d, a, v, s), 0) == 0
               for a in range(32) for d in range(32) for (v, s) in h)
    assert all(sum(metric(v) * coefficient(gamma[v], out, spinor) * value
                   for (a, d, v, spinor), value in perturbation.items()
                   if a == outer and d == inner) == 0 for out in range(32))

    def raw_two(a, b, c):
        action = pair_gamma(gamma, charge, a, b)
        return sum(coefficient(action, inner, spinor) * value
                   for (vector, spinor), value in h.items() if vector == c)

    d_psi_three = {}
    for a, b_axis, c in combinations(range(11), 3):
        value = Fraction(metric(c) * raw_two(a, b_axis, c)
                         - metric(b_axis) * raw_two(a, c, b_axis)
                         + metric(a) * raw_two(b_axis, c, a), 48)
        if value:
            d_psi_three[(a, b_axis, c)] = value
    assert d_psi_three[(1, 2, 3)] == Fraction(sign, 48)

    # The p=3 channel enters D Delta under Eq. (1)/(24). This is only
    # an input-channel check: other p-form channels can cancel after Eq25.
    g123 = product(product(gamma[1], gamma[2]), gamma[3])
    delta_output, delta_sign = g123[0]
    assert delta_sign in (-1, 1)
    p3_d_delta_cell = d_psi_three[(1, 2, 3)] * delta_sign

    # A wrong symmetric perturbation would change the anticommutator.
    wrong_pair_residual = 2 * h[(1, 0)]
    assert wrong_pair_residual == 2

    receipt = {
        "schema": "fk-second-jet-typing-probe-v1",
        "clifford_payload_sha256": LAYOUT["sha256"],
        "normal_form_anticommutator": "{D_a,D_b}H=i(C Gamma^v)_{ab} p_v H",
        "momentum": {"0": 1},
        "free_antisymmetric_pair": [outer, inner],
        "h_hat_nonzero_entries": [{"vector": v, "spinor": s, "coefficient": x}
                                  for (v, s), x in sorted(h.items())],
        "gamma_trace_residual_cells": 0,
        "anticommutator_perturbation_residual_cells": 0,
        "d_psi_three_123_perturbation": str(d_psi_three[(1, 2, 3)]),
        "opposite_perturbation_difference": str(2 * d_psi_three[(1, 2, 3)]),
        "eq1_single_p3_term_to_d_delta_cell": str(p3_d_delta_cell) + "i",
        "wrong_symmetric_pair_anticommutator_residual": wrong_pair_residual,
        "physical_gravitino_extraction_identified": False,
        "physical_A3_identified": False,
        "full_eq25_p1_p3_p4_p5_cancellation_checked": False,
        "physical_susy_curl_test_performed": False,
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(OUT)
    print(json.dumps(receipt, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
