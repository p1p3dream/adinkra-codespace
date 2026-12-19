#!/usr/bin/env python3
"""Join the literal selected equation quotient to the finite ordinary resolutions."""

import argparse
from hashlib import sha256
import json
from math import comb
from pathlib import Path

from seal_selected_vertex_torsion_Betti import weyl_dimension
from solve_descendant_prolongations import axpy
from verify_primitive_curvature_local_resolution import clifford, wedge
from verify_selected_equation_q_factorization import ETA, cross_trace, exterior_slot, masks


FK = "results/fk_eq40_20261031/"
INPUTS = {
    "top_readout": (
        FK + "physical-dual-typed-first-local-gauge-20261119/frozen-null-top-volume-readout-20261119/sealed.json",
        "3944894e78e0fb647bc3ba8ce638205cb8d6a40068da39a53cf3735881fbd35b",
    ),
    "vertex_Tor": (
        FK + "physical-fk-selected-vertex-torsion-Betti-20261120/exact.json",
        "602dbb943ee04198ff9b5859d0c93fafe887a255f3fe5395dbfa61878455dde8",
    ),
    "q_factorization": (
        FK + "physical-fk-selected-equation-q-factorization-20261120/exact.json",
        "4d2f6944c1de18360e6ae6e2c445aa45701b4d236f0e414f85adcf4f41ec1654",
    ),
    "regularity": (
        "results/physical_module_regularity_v1/device_report.json",
        "3ba81eaedd15663f45647fa60b34cae6066f7db6a3b57b5384a19248b4e8a883",
    ),
    "fourform": (
        "results/fourform_finite_seed_homotopy_v1/device_report.json",
        "eaba8fcc11a8bc31066c869e8f16aa87fd764cfa2641ac08d04f97a3b0eaa49d",
    ),
    "rarita": (
        "results/fermion_finite_gauge_resolution_v1/device_report.json",
        "674dacc6b73a03b61be87cad7d1359232342d311144896d63ee0b8a2a585c9fa",
    ),
    "riemann": (
        "results/weyl_finite_gauge_resolution_v1/device_report.json",
        "395dfca6a3d19a7182cfd38b17a63ec8db3e440ef0e1c38326d7cb213dd1b372",
    ),
    "clifford": (
        FK + "physical-fk-pure-primitive-source-20261119/null-clifford-section-complete-fixture.json",
        "869254be42a5e544b92fe042743c3f14e38bdad7ca8be4d563e0b20e40037928",
    ),
}


def section_join(gamma):
    pc = [tuple(int(i in (u, v)) for i in range(11))
          for u in range(11) for v in range(u, 11)]
    coordinate = [p for p in pc if sum(p) == 1]
    # T and delta are anticommuting traces on every spinor two-form.
    # On the actual gamma-traceless input, the November inverse of
    # (2-WT) therefore acts by one-half on delta Y.
    rarita = 0
    for p in coordinate:
        for m in masks(2):
            for s in range(32):
                v = {(m, s): 1}
                x = clifford(gamma, wedge(p, v, True), False)
                axpy(x, wedge(p, clifford(gamma, v, False), True), 1)
                assert x == {}
                rarita += 1
    # On arbitrary double forms, trace of the contracted metric equals
    # the double p-contraction of Ricci. On the Weyl head both are zero.
    weyl = 0
    for p in pc:
        for m in masks(2):
            for n in masks(2):
                w = {(m, n): 1}
                twice = exterior_slot(p, exterior_slot(p, w, 0, True), 1, True)
                tr = cross_trace(twice)
                ric = cross_trace(w)
                rhs = exterior_slot(p, exterior_slot(p, ric, 0, True), 1, True)
                assert tr == rhs
                weyl += 1
    assert rarita == 19_360 and weyl == 199_650
    # Half-normalization is a nonzero constant rescaling; the first
    # field map and every kernel in the old linear complex agree.
    return {"rarita_trace_contraction_columns": rarita, "weyl_traceless_double_contraction_columns": weyl}


def certify(root):
    data = {}
    for key, (rel, pin) in INPUTS.items():
        blob = (root / rel).read_bytes()
        assert sha256(blob).hexdigest() == pin, key
        data[key] = json.loads(blob)
    assert data["top_readout"]["global_exact_shell_top_volume_isomorphism_to_ordinary_Euler_curvature_module"]
    assert data["top_readout"]["readout_ranks"]["all"] == 256
    assert data["q_factorization"]["saturated_torsion_free_quotient_is_image_J"]
    assert all(data[k]["passed"] and data[k]["bad"] == 0
               for k in ("regularity", "fourform", "rarita", "riemann"))
    weights = ((2,2,2,2,0), (3,3,1,1,1), (4,4,0,0,0))
    rows = {}
    sums = [0] * 10
    for name, weight, reference in zip(("fourform", "rarita", "riemann"), weights,
                                         data["regularity"]["sectors"], strict=True):
        section = [weyl_dimension((weight[0]+2*i, *weight[1:])) for i in range(24)]
        numerator = [sum((-1)**j * comb(11,j)*section[i-j] for j in range(min(i,11)+1))
                     for i in range(len(section))]
        past = reference["projective_dimension_over_T"]
        betti = [(-1)**i*numerator[i] for i in range(past+1)]
        assert not any(numerator[past+1:])
        assert betti == reference["betti_over_T"][:past+1] and all(v > 0 for v in betti)
        assert sum((-1)**i*v for i,v in enumerate(betti)) == 0
        rows[name] = betti
        for i,v in enumerate(betti):
            sums[i] += v
    assert rows["fourform"] == data["fourform"]["dimensions"]
    assert rows["riemann"] == data["riemann"]["dimensions"][:10]
    assert data["rarita"]["projector_checks"] == 96_800
    assert data["rarita"]["second_recovery_checks"] == 108_900
    old = data["vertex_Tor"]["full_central_polynomial_ring"]
    z = [sums[0]+old["ambient_cokernel_beta_1"], *sums[1:]]
    assert z[:2] == old["torsion_free_quotient_beta_1_2"] and z[-1] == 87
    assert sum((-1)**i*v for i,v in enumerate(z)) == old["ambient_cokernel_beta_1"]
    return {
        "schema": "11d-saturated-selected-explicit-finite-central-resolution-v1",
        "input_sha256": {key: pin for key, (_, pin) in INPUTS.items()},
        "fixed_ordinary_section_to_actual_top_readout": section_join(data["clifford"]["gamma_columns"]),
        "physical_shell_betti_over_central_polynomial_ring": rows,
        "saturated_equation_cokernel_betti_1_through_10": z,
        "saturated_equation_cokernel_projective_dimension_at_vertex": 10,
        "saturated_equation_cokernel_depth_at_vertex": 1,
        "mapping_cone_over_full_central_polynomial_ring": True,
        "all_actual_map_formulas_in_companion_note": True,
        "dense_PBW_matrices_exported": False,
        "finite_right_PBW_resolution_claim": False,
        "independent_frozen_K_claim": False,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    a = parser.parse_args()
    result = certify(a.root)
    with a.output.open("x", encoding="utf-8") as out:
        json.dump(result, out, indent=2, sort_keys=True)
        out.write("\n")
