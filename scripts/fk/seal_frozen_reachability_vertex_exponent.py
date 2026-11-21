#!/usr/bin/env python3
"""Verify the wall, polynomial transport and exponent arithmetic for arbitrary bases."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

from seal_selected_vertex_torsion_Betti import weyl_dimension


INPUTS = {
    "cone": (
        "physical-fk-saturated-selected-central-resolution-20261120/exact.json",
        "7696a2231ed5d058b155e1e4410bb9e44f4d3993458fa520f4fb1003b495fa20",
    ),
    "q_factorization": (
        "physical-fk-selected-equation-q-factorization-20261120/exact.json",
        "4d2f6944c1de18360e6ae6e2c445aa45701b4d236f0e414f85adcf4f41ec1654",
    ),
    "literal_null_transport": (
        "physical-dual-typed-first-local-gauge-20261119/frozen-selected-S0-punctured-global-20261120/exact.json",
        "e7d4943362bef3ace81badacf12aa68d334f1250164bb151983e00606cbef7ea",
    ),
    "source_extension": (
        "physical-fk-frozen-central-null-nonsplitting-20261120/pole-bound-sealed.json",
        "b49ef0a8f3ec115829aef1455bbd00e93cfbd87b6ed98b5e25250295eadf3f53",
    ),
    "arbitrary_base_boundary": (
        "physical-fk-frozen-global-normal-torsion-filtration-20261120/sealed.json",
        "cc17fac4fc4373db2183a2ed76dce64f74c2036eed4a37d6a8c8bcf2dc3d62b2",
    ),
}


def bottle_sector(first, tail):
    # The only moving coordinate is first+2*d. Degree one is possible
    # only between its finite Weyl walls; the extremes have lengths 0,9.
    rho = (9,7,5,3,1)
    out = {}
    for d in range(-20, 21):
        w = (first+2*d, *tail)
        if 0 in w or len(set(map(abs, w))) != len(w):
            continue
        n = sum(x < 0 for x in w)
        n += sum((w[i] < w[j]) + (w[i]+w[j] < 0)
                 for i in range(5) for j in range(i+1, 5))
        if n == 1:
            highest = tuple(x-y for x,y in zip(sorted(map(abs, w), reverse=True), rho, strict=True))
            out[d] = weyl_dimension(highest)
    assert first-40 < -max(tail) and first+40 > max(tail)
    return out


def certify(root):
    data = {}
    for key, (rel, digest) in INPUTS.items():
        blob = (root / rel).read_bytes()
        assert sha256(blob).hexdigest() == digest
        data[key] = json.loads(blob)
    assert data["cone"]["saturated_equation_cokernel_depth_at_vertex"] == 1
    assert "J = q I - E H" in data["q_factorization"]["identities"]
    assert data["literal_null_transport"]["transport_checks"]["boost_spin_projectors_ranks"] == [16,16]
    assert data["source_extension"]["full_frozen_class_nonzero_and_killed_by"] == "m^8"
    assert data["arbitrary_base_boundary"]["ambient_selected_vertex"]["ambient_kernel_dimension"] == 4026
    h = {"Maxwell": bottle_sector(7,(9,7,5,1)),
         "Rarita": bottle_sector(6,(10,6,4,2)),
         "Einstein": bottle_sector(5,(11,5,3,1))}
    assert h == {"Maxwell": {}, "Rarita": {1:32}, "Einstein": {1:11,2:55}}
    shell_vertex_torsion_bound = max(max(row)-min(row)+1 for row in h.values() if row)
    assert data["cone"]["physical_shell_betti_over_central_polynomial_ring"]["riemann"][-2:] == [594,55]
    shell_vertex_torsion_dimension = sum(sum(slots.values()) for slots in h.values())
    assert shell_vertex_torsion_dimension == 98
    pbw_pole = max(min(i,32-i) for i in range(33))
    # Number of exterior/individual vector factors and spinor factors
    # in the tensor equation rows. A vector exterior factor has only
    # a rank-one polar part, independently of its degree.
    row_types = {"Maxwell": (1,0), "Rarita": (1,1), "Einstein_and_Bianchi": (2,0),
                 "matter_descendant": (1,1), "metric_selector": (2,1)}
    external_poles = {key:2*v+s for key, (v,s) in row_types.items()}
    both_sides = 2*(pbw_pole+max(external_poles.values()))
    assert both_sides % 2 == 0
    chart_bound = both_sides//2
    stable_bound = chart_bound+shell_vertex_torsion_bound
    reach = stable_bound+8
    assert (chart_bound, shell_vertex_torsion_bound, stable_bound, reach) == (21,2,23,31)
    return {
        "schema": "11d-frozen-uniform-arbitrary-coefficient-reachability-vertex-v1",
        "input_sha256": {key: pin for key, (_, pin) in INPUTS.items()},
        "H1_of_quadric_bundles_in_ordinary_twists": h,
        "vertex_torsion_dimension_for_Cbar_mod_q": shell_vertex_torsion_dimension,
        "vertex_torsion_annihilator_exponent_for_Cbar_mod_q": shell_vertex_torsion_bound,
        "external_equation_transport_tau_poles": external_poles,
        "PBW_transport_tau_pole": pbw_pole,
        "chart_projection_a_denom_exponent_at_most": chart_bound,
        "central_stable_identity_origin_exponent_at_most": stable_bound,
        "uniform_reachability_defect_origin_exponent_at_most": reach,
        "reachability_defect_also_q_annihilated": True,
        "minimal_exponent_claim": False,
        "new_independent_frozen_K_claim": False,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    a = parser.parse_args()
    result = certify(a.root)
    with a.output.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, indent=2, sort_keys=True)
        stream.write("\n")
