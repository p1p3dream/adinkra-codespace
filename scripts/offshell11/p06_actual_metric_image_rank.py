#!/usr/bin/env python3
"""Exact receipt for the saved constrained rank-120 metric-sector injection."""

from fractions import Fraction
from pathlib import Path
import hashlib
import json
from math import comb

ROOT = Path(__file__).resolve().parents[2]
TRACE = ROOT / "results/constrained_construction_trace_lift_v1/normal.json"
TRACE_SEAL = ROOT / "results/constrained_construction_trace_lift_v1/sealed_report.json"
PREFLIGHT = ROOT / "results/scalar_120_quotient_preflight_v1/device.json"
PREFLIGHT_SEAL = ROOT / "results/scalar_120_quotient_preflight_v1/sealed_report.json"
FACTOR = ROOT / "results/scalar_120_mass_shell_factor_v1/device.json"
OUT = ROOT / "docs/11d-offshell-work/P06/actual-image-metric-rank55.json"


def coefficient(q, degree):
    # [t^degree](1+t)^(8-q)*(1-t)^(8+q)
    return sum((-1) ** (degree - left) * comb(8 - q, left) * comb(8 + q, degree - left)
               for left in range(8 - q + 1)
               if 0 <= degree - left <= 8 + q)


def bind(path):
    return {"path": str(path.relative_to(ROOT)), "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}


def main():
    trace = json.loads(TRACE.read_text())
    preflight = json.loads(PREFLIGHT.read_text())
    factor = json.loads(FACTOR.read_text())
    assert trace["passed"] and preflight["passed"] and factor["passed"]
    assert trace["plus_coefficients"] == [-527104, 1412864, -40483840]
    assert trace["denominator"] == 819 and trace["minus_is_opposite"]
    assert preflight["nonzero_reference_image_cells"][0] == 136
    assert preflight["reference_image_modular_ranks"][0] == 28
    assert preflight["filter_at_six"] == 87178291200
    assert factor["constant"] == -135135
    profile = [coefficient(6, degree) for degree in (12, 14, 16)]
    assert profile == [364, 64, 1]
    correction = sum(Fraction(numerator * value, trace["denominator"])
                     for numerator, value in zip(trace["plus_coefficients"], profile))
    assert correction == Fraction(-2252800, 13)
    selected_a = 660
    primitive_omega = 256 * selected_a
    scalar_amplitudes = {}
    for branch, sign in (("plus", 1), ("minus", -1)):
        selected_v = primitive_omega + sign * correction
        assert selected_v != 0
        scalar_amplitudes[branch] = {
            "V_sigma_on_selected_A_plus_660_line": str(selected_v),
            "J_sigma_inverse_metric_on_selected_line": str(21 * selected_v),
            "Fhat_on_selected_line_at_s_one": str(preflight["filter_at_six"] * 1320),
            "scalar_quotient_image_nonzero": True,
        }
    receipt = {
        "schema": "offshell11-p06-actual-image-metric-rank55-v1",
        "carrier": "I_sigma=Fhat120(C_sigma), each sign branch",
        "existing_source_map": "J_sigma(h)=U_sigma(STF h)+(21/11)tr(h)V_sigma",
        "certified_compositions_imported": [
            "M_sigma J_sigma=0",
            "N_old J_sigma=0",
            "F120 J_sigma(p sym xi)=0",
            "F120=s^4 Fhat120 with Fhat120 polynomial and ambient U torsionfree",
        ],
        "derived_gauge_identity": "Fhat120 J_sigma(p sym xi)=0 over Q[p] by cancellation of nonzero s^4",
        "generic_nonnull_stabilizer": "Spin(10)",
        "metric_gauge_quotient_decomposition": {"traceless_spatial": 54, "spatial_scalar": 1},
        "traceless_54_nonzero_witness": {
            "prior_reference_h0_nonzero_cells": 136,
            "prior_reference_h0_modular_rank_lower_bound": 28,
            "reason_full_54_injective": "nonzero equivariant map from irreducible Spin(10) 54 has zero kernel",
        },
        "selected_q6_profile": {
            "B12_B14_B16": profile,
            "correction_plus": str(correction),
            "primitive_Omega_equals_256A_selected_value": primitive_omega,
            "scalar_quotient_representative": "spatial trace h_ij=delta_ij is gauge-equivalent to inverse metric G^-1; J_sigma(G^-1)=21 V_sigma",
            "branches": scalar_amplitudes,
        },
        "actual_metric_sector_generic_nonnull_rank": {"plus": 55, "minus": 55},
        "doubled_grade": {"J_sigma_source": -16, "Fhat120_operator": 32, "image": 16},
        "not_the_theta22_grade14_test": True,
        "input_bindings": [bind(path) for path in (TRACE, TRACE_SEAL, PREFLIGHT, PREFLIGHT_SEAL, FACTOR)],
        "boundary": "Actual gauge-descending metric-sector injection at generic non-null momentum only. No three-form, gravitino, full 175|320 retention, strict old Q action, null physical-socle identification, action, or off-shell formulation follows.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(OUT)
    print(json.dumps({"profile": profile, "correction": str(correction),
                      "branches": scalar_amplitudes,
                      "rank": receipt["actual_metric_sector_generic_nonnull_rank"]}, indent=2))


if __name__ == "__main__":
    main()
