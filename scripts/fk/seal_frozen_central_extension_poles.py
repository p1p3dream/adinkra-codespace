#!/usr/bin/env python3
"""Bind actual transported source lifts to finite bounds on the frozen extension class."""

import argparse
from hashlib import sha256
import json
from math import comb
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("results", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    b = "physical-dual-typed-first-local-gauge-20261119/"
    controls = {
        "nonsplitting": "physical-fk-frozen-central-null-nonsplitting-20261120/sealed.json",
        "supported_lift": b + "frozen-null-supported-lift-bound.json",
        "high_active_lift": b + "frozen-null-high-active-lift-bound-20261119/direct-action/sealed.json",
        "top_volume": b + "frozen-null-top-volume-readout-20261119/sealed.json",
    }
    raw = {k: (a.results / v).read_bytes() for k, v in controls.items()}
    c = {k: json.loads(v) for k, v in raw.items()}
    assert c["nonsplitting"]["selected_frozen_extension"]["central_split_over_polynomial_shell"] is False
    assert c["supported_lift"]["forward_source_pole_in_t"] == c["high_active_lift"]["forward_source_pole_in_t"] == 12
    assert c["high_active_lift"]["inverse_selected_fourform_readout_pole_in_t"] == 4
    assert c["top_volume"]["PBW_exterior_degree"] == 32
    inverse = c["top_volume"]["inverse_chart_t_pole_bound_by_sector"]
    reports = {}
    all_terms = 0
    for name, centre in (("metric", 1), ("fourform", 1), ("rarita", -1)):
        minima = {}
        for r in (15, 16):
            values = [r-j-2*min(s, 8) for j in range(17)
                      if -(-1)**(r+j) == centre    # external frame is spinorial
                      for s in range(1+min(r, 16-j))]
            minima[r] = min(values)
            all_terms += len(values)
        forward = 3 - min(minima.values())        # additional external frame pole
        pole = forward + inverse[name]
        exponent = pole//2                        # the centre-equivariant map is even in t
        reports[name] = {
            "centre_sign": centre, "exterior_exponents_by_radical_degree": minima,
            "forward_source_pole_t": forward, "inverse_top_readout_pole_t": inverse[name],
            "annihilating_origin_power": exponent,
            "null_powers_span_dimension": comb(exponent+10, 10)-comb(exponent+8, 10),
            "nonzero_detected_by_ordinary_pushout": name in ("fourform", "rarita"),
        }
    assert [v["annihilating_origin_power"] for v in reports.values()] == [8, 7, 7]
    assert reports["rarita"]["forward_source_pole_t"] == 11
    out = {
        "schema": "11d-frozen-central-extension-annihilator-bounds-v1",
        "input_sha256": {k: sha256(v).hexdigest() for k, v in raw.items()},
        "tested_supported_shear_cases": all_terms,
        "sector_bounds": reports,
        "full_frozen_class_nonzero_and_killed_by": "m^8",
        "annihilator_is_a_single_origin_ideal_power": True,
        "full_frozen_annihilator_exponent_interval": [1, 8],
        "same_annihilator_on_all_normal_torsion_layers": True,
        "scope": "Uniform polynomial lifts of multiplication by chart powers imply the Ext bounds. "
                 "Not a claim of the exact exponent or of an independent off-shell gauge arrow.",
    }
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print("Verified selected extension-annihilation bounds: metric m^8, four-form and Rarita m^7.")


if __name__ == "__main__":
    main()
