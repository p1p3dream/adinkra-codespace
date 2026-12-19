#!/usr/bin/env python3
"""Independent integer PBW witness against Eq. (40) on a vector gauge trial."""

import hashlib
import json
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from pathlib import Path

from eq40_nonzero_h_canary import (
    LAYOUT, ROOT, SOURCE, SPINOR, VECTOR, coefficient, metric, pair_gamma,
    permutation, product,
)


OUT = ROOT / "results/fk_eq40_20261031/eq40-vector-gradient-leading-obstruction.json"


def metric_rows(gamma, charge, dual_spinor_projection=False):
    """Check the metric map before any Riemann composition at formal p."""
    raised = [product(g, charge) for g in gamma]
    lower = [product(charge, g) for g in gamma]
    defects = []
    exterior_counts = []
    transverse_compensator_independent = []
    for parameter in range(VECTOR):
        observed = {}
        exterior_count = 0
        for a, c in combinations_with_replacement(range(VECTOR), 2):
            # Coefficient matrix of D_d D_e, with the common i/(16*11)
            # removed. The two summands convert inverse frame to metric.
            coefficients = Counter()
            for i, j in ((a, c), (c, a)):
                frame_sign = -metric(i) * metric(j)
                if j == parameter:
                    for e, (d, sign) in enumerate(raised[i]):
                        coefficients[d, e] += 11 * frame_sign * sign
                correction = product(product(raised[i], gamma[j]), gamma[parameter])
                # Conjugating the two mixed gamma factors by C is
                # equivalent to replacing each by -Gamma^T, or flipping
                # the relative sign when exactly one vector slot is time.
                variance = (metric(j) * metric(parameter)
                            if dual_spinor_projection else 1)
                for e, (d, sign) in enumerate(correction):
                    coefficients[d, e] -= frame_sign * metric(parameter) * variance * sign
            exterior_count += sum(coefficients[d, e] != coefficients[e, d]
                                  for d, e in combinations(range(SPINOR), 2))
            for p in range(VECTOR):
                # Use numerator over 352. i*{D,D}/2 contributes the minus.
                actual = -sum(sign * coefficients[d, e]
                              for e, (d, sign) in enumerate(lower[p]))
                if a == c and p == parameter:
                    scale_sign = 1 if dual_spinor_projection else metric(parameter)
                    actual -= 64 * metric(a) * scale_sign
                expected = (-352 if dual_spinor_projection else -288) * metric(parameter) * (
                    (c == parameter and a == p) + (a == parameter and c == p)
                )
                if actual != expected:
                    defects.append([parameter, a, c, p, actual - expected])
                observed[a, c, p] = actual
        exterior_counts.append(exterior_count)
        if parameter:
            transverse = 2 if parameter == 1 else 1
            transverse_compensator_independent.append(
                [parameter, transverse, observed[0, 0, parameter]
                 + observed[transverse, transverse, parameter]])
    return defects, exterior_counts, transverse_compensator_independent


def main():
    payload = SOURCE.read_bytes()
    assert len(payload) == LAYOUT["expected_bytes"]
    assert hashlib.sha256(payload).hexdigest() == LAYOUT["sha256"]
    offset = 8 + 2 * 1024 * 8
    gamma = [permutation(payload[offset + a * 1024:offset + (a + 1) * 1024])
             for a in range(VECTOR)]
    charge = permutation(payload[offset + VECTOR * 1024:offset + (VECTOR + 1) * 1024])
    assert product(charge, charge) == [(a, -1) for a in range(SPINOR)]
    charge_inverse = [(row, -sign) for row, sign in charge]
    for g in gamma:
        conjugate = product(product(charge, g), charge_inverse)
        assert all(conjugate[row] == (col, -sign)
                   for col, (row, sign) in enumerate(g))
    defects, exterior_counts, invariant = metric_rows(gamma, charge)
    assert defects and all(row[0] != 0 for row in defects)
    assert exterior_counts[0] == 0
    assert invariant == [[a, 2 if a == 1 else 1, 128] for a in range(1, VECTOR)]
    dual_defects, dual_exterior, dual_invariant = metric_rows(gamma, charge, True)
    assert not dual_defects and dual_exterior == [0] * VECTOR
    assert all(not value for _, _, value in dual_invariant)
    # For Xi^0, the projection gives H^c=(Gamma^c Gamma^0) D / 11
    # in each spatial slot. The unprojected D Xi^0 has no spatial slot.
    h = {c: product(gamma[c], gamma[0]) for c in (1, 2, 3)}
    # Check all 32 generation columns of the projection satisfy gamma trace.
    assert metric(0) == -1
    for e in range(SPINOR):
        trace = [0] * SPINOR
        for a in range(VECTOR):
            term = product(product(gamma[a], gamma[a]), gamma[0])[e]
            trace[term[0]] += metric(a) * term[1]
        row, val = gamma[0][e]
        trace[row] -= 11 * val
        assert not any(trace)
    triples = [(1, 2, 3, 1), (1, 3, 2, -1), (2, 3, 1, 1)]
    contractions = [(product(pair_gamma(gamma, charge, a, b), h[c]), sign)
                    for a, b, c, sign in triples]
    terms = []
    for d, e in combinations(range(SPINOR), 2):
        # Descending normal form D_e D_d; anticommutator has no exterior
        # factor and therefore cannot affect this two-D coefficient.
        numerator = sum(sign * (coefficient(op, e, d) - coefficient(op, d, e))
                        for op, sign in contractions)
        value = Fraction(numerator, 48 * 11)
        if value:
            terms.append([e, d, value.numerator, value.denominator])
    assert terms == [[a + 16, a, 1, 88] for a in range(16)]
    report = {
        "schema": "fk-eq40-vector-gradient-leading-obstruction-v1",
        "passed": True,
        "gauge_trial": "H_hat = P_320 D Xi",
        "vector_parameter": 0,
        "vector_metric_parameter_count": VECTOR,
        "metric_momentum_coefficients_checked": VECTOR * 66 * VECTOR,
        "trial_scale_companion": "delta Psi = sum_a eta_aa p_a Xi^a / 11",
        "time_parameter_metric_is_component_gauge": True,
        "time_parameter_metric_gauge_coefficient": "-9/11 times (p_a Xi_b + p_b Xi_a)",
        "trial_metric_defects_relative_to_the_same_gauge_coefficient": defects,
        "metric_nonzero_two_d_terms_by_parameter": exterior_counts,
        "dual_spinor_projector_trial": {
            "changed_projection": "conjugate both mixed spinor gamma factors by C",
            "scale": "sum_a p_a Xi^a / 11",
            "component_metric_gauge_match_all_eleven_columns": True,
            "component_metric_gauge_coefficient": "-(p_a Xi_b + p_b Xi_a)",
            "conditional_eq40_witness_for_time_parameter": "-1/88",
            "boundary": "For the time direction the dual trial flips every spatial H correction, hence also the degree-two coefficient in Psi_123. This is a relative-variance control, not a globally transported projector, proof of physical F, or a physical K.",
        },
        "transverse_metric_sum_per_spatial_parameter_numerator_over_352": invariant,
        "spatial_parameter_obstruction": "At p=e_a, a spatial, the sum of the 00 and a-transverse spatial diagonal metric responses is 4/11. It is independent of any scale shift, which changes these two diagonal entries with opposite signs. Linearized diffeomorphisms give zero in both entries, and the corresponding sum of sectional curvatures equals 4/11.",
        "curvature_axes": [0, 1, 2, 3],
        "momentum_axis": 0,
        "descending_pbw_witness_terms": terms,
        "possible_pbw_pairs_checked": 496,
        "clifford_payload_sha256": LAYOUT["sha256"],
        "verifier_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "scope": "The p_0 D_16 D_0 coefficient of (p wedge P40 K_H)_0123 is 1/88. The frozen projector trial does not furnish a full metric gauge, and the relative dual trial with full metric gauge still has the opposite nonzero Eq. (40) witness. These are checks of specified assemblies, not a physical K or a no-go for another A3.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(hashlib.sha256(OUT.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
