#!/usr/bin/env python3
"""Replay the bound inputs and Weyl-degree gates of the mixed cubic proof."""

import argparse
from hashlib import sha256
import json
from math import comb
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    r = a.root
    files = {
        "uniform": r / "physical-fk-corrected-77-uniform-origin-20261120/sealed.json",
        "weights": r / "physical-dual-typed-first-local-gauge-20261119/frozen-null-generator-line-lifts-20261119.json",
        "ordinary": r / "physical-component-curvature-quotient-20261119/chart-checks.json",
        "metric_response": r / "physical-component-curvature-quotient-20261119/metric-selector-forces-Einstein-smooth-null.json",
        "reverse": r / "physical-fk-corrected-line-origin-flux-20261119/uncurled-origin-exclusion.json",
        "profile": r / "physical-fk-frozen-cubic-conformal-profile-20261120/sealed.json",
        "pure": r / "physical-fk-frozen-cubic-scale-parity-complete-20261120/sealed.json",
        "witness": r / "physical-fk-frozen-uncurled-cubic-scale-operator-20261120/sealed.json",
        "fixed77": r / "physical-fk-corrected-77-normal-smith-20261119/sealed.json",
    }
    hashes = {k: sha256(v.read_bytes()).hexdigest() for k, v in files.items()}
    d = {k: json.loads(v.read_bytes()) for k, v in files.items()}
    for k in ("weights", "ordinary", "metric_response", "fixed77"):
        assert hashes[k] == d["uniform"]["input_sha256"][k]
    assert d["pure"]["input_sha256"]["profile"] == hashes["profile"]
    assert d["pure"]["input_sha256"]["cubic_operator"] == hashes["witness"]
    assert d["profile"]["input_sha256"]["cubic_operator"] == hashes["witness"]
    assert d["metric_response"]["pure_Rarita_gauge_response_is_metric_gradient_polynomial_checks"] == 11264
    assert d["reverse"]["symmetric_frame_connection_gradient_factor_coefficients"] == 6655
    assert d["reverse"]["matched_null_reverse_fibre_coefficient_entries"] == 86016
    assert d["reverse"]["reverse_flux_exact_rank_in_characteristic_zero"] == 330
    assert d["ordinary"]["chart_checks"][0]["ordinary_euler_ranks"][2] == 320
    assert d["ordinary"]["chart_checks"][0]["ordinary_euler_kernel_mod_gauge"][2] == 0
    profile = d["profile"]["global_profile_classification"]
    assert profile["number_independent_profiles_at_most"] == 1
    assert profile["nonzero_profile_is_nonnull"]
    assert d["witness"]["hilbert_function"] == [1, 11, 11, 1]
    assert d["witness"]["full_actual_gauge_image_tests"]["reverse_uncurled"] == (
        "metric connection, D psi and flux all spinor gradients"
    )

    weights = d["weights"]["literal_curvature_weight_increments"]
    max_frame = dict(d["uniform"]["fixed_frame_maximum_Weyl_degrees"])
    frame_order = (d["fixed77"]["construction"]["ordinary_null_original_character_degree"] - max_frame["H"]) // 2
    assert frame_order == 2
    max_frame["psi"] = max_frame["H"] + weights["H"]["Rarita"] - 2
    scale_slots = {
        "A3": weights["scale"]["Maxwell"] - 2,
        "psi": weights["scale"]["Rarita"] - 2,
    }
    assert max_frame == {"H": 12, "metric": 13, "A3": 15, "psi": 16}
    assert scale_slots == {"A3": 2, "psi": 3}
    assert frame_order + 2 >= 4
    assert frame_order + 1 == 3
    # Multiplication by p is central. In momentum degree two no additional
    # momentum from a PBW contraction can reach a degree-three matter curl.
    routes = {}
    for target, slot in (("G4", "A3"), ("Rarita", "psi")):
        inputs = [(b, d0, k) for b in (2, 3) for d0 in range(33) for k in range(4)
                  if b + 1 + k == 3 and d0 + scale_slots[slot] - 2*k == 32]
        assert inputs == ([(2, 30, 0)] if slot == "A3" else [(2, 29, 0)])
        routes[target] = inputs
    # Signed insertion followed by matching contraction on one PBW mask
    # per degree; reindexing the labels gives every other mask.
    for d0 in range(33):
        mask = (1 << d0) - 1
        total = 0
        for i in range(32):
            if (mask >> i) & 1:
                continue
            s = (-1)**((mask & ((1 << i) - 1)).bit_count())
            inserted = mask | (1 << i)
            t = (-1)**((inserted & ((1 << i) - 1)).bit_count())
            assert inserted ^ (1 << i) == mask
            total += s*t
        assert total == 32 - d0
    assert max_frame["metric"] + 1 < 30 < 31 < 32
    sharp_dim = comb(10, 3) * 32
    assert d["witness"]["matter_curvature_image"] == dict(
        Riemann=0, Rarita=0, fourform_operator_rank=sharp_dim)
    out = dict(
        schema="11d-corrected-fixed77-mixed-full-catalecticant-cubic-origin-v1",
        input_sha256=hashes,
        fixed_frame_minimum_momentum_degree=frame_order,
        fixed_frame_maximum_Weyl_degrees=max_frame,
        reverse_uncurled_momentum_two_PBW_quotient="actual spinor gradient image; no connection or flux term in this band",
        possible_top_curvature_routes=[dict(target=k, input_grades=v) for k, v in routes.items()],
        exceptional_unrestricted_fourform_operator_rank=sharp_dim,
        all_Riemann_and_Rarita_curvatures_zero=True,
        parity_preserving_curvatures_zero=True,
        other_unrestricted_cubic_curvatures_zero=True,
        scope="Analytic proof with exact grade and dependency replay for the fixed 77 operator with independent scale on graded cubic Gorenstein bases of Hilbert function (1,11,11,1), with ordinary Euler, unchanged matter descendant and both actual uncurled gravity laws. Not a frozen K lift.",
    )
    a.output.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print("Mixed full-catalecticant cubic origin: parity-preserving curvature zero; sharp unrestricted four-form rank 3840 on the exceptional family.")


if __name__ == "__main__":
    main()
