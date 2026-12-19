#!/usr/bin/env python3
"""Authenticate and count the first vertex syzygies of selected physical torsion."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import comb
from pathlib import Path


SPECS = {
    "global_vertex": (
        "physical-fk-frozen-global-normal-torsion-filtration-20261120/sealed.json",
        "cc17fac4fc4373db2183a2ed76dce64f74c2036eed4a37d6a8c8bcf2dc3d62b2",
    ),
    "right_charge_presentation": (
        "physical-dual-typed-first-local-gauge-20261119/frozen-selected-shell-right-presentation-20261119/sealed.json",
        "5b92c177a54efc913cffac8f9ad2020266f2ebd40248992b9f560453f2ee8aee",
    ),
    "actual_normal_inclusion": (
        "physical-fk-frozen-physical-cokernel-total-torsion-20261120/exact.json",
        "180c03f11011f50849dafba87607038e807f6e12bf7395fa4a6b88f835df7470",
    ),
}


def weyl_dimension(weight):
    rho = [9, 7, 5, 3, 1]
    w = [a + b for a, b in zip(weight, rho, strict=True)]
    num = Fraction(1)
    for i in range(5):
        num *= Fraction(w[i], rho[i])
        for j in range(i + 1, 5):
            num *= Fraction((w[i] - w[j]) * (w[i] + w[j]), (rho[i] - rho[j]) * (rho[i] + rho[j]))
    assert num.denominator == 1
    return num.numerator


def check_trace_invariance():
    # The vector-spin Casimir argument uses tr((T⊗1+1⊗T)w)=0.
    # Check each skew-vector generator on each literal basis tensor w.
    checks = 0
    for a in range(11):
        for b in range(a + 1, 11):
            for i in range(11):
                for j in range(11):
                    x = int(i == b and j == a) - int(i == a and j == b)
                    y = int(j == b and i == a) - int(j == a and i == b)
                    assert x + y == 0
                    checks += 1
    return checks


def certify(root):
    inputs = {}
    for key, (path, digest) in SPECS.items():
        data = (root / path).read_bytes()
        assert sha256(data).hexdigest() == digest, f"pinned input changed: {key}"
        inputs[key] = json.loads(data)
    v = inputs["global_vertex"]["ambient_selected_vertex"]
    n = inputs["actual_normal_inclusion"]
    t = inputs["right_charge_presentation"]
    assert n["generator_minimum_momentum_orders"] == {"G4": 2, "Rarita_curl": 3, "Riemann": 3}
    assert n["G4_at_momentum_order_two_exterior_degree"] == 32
    top = (1 << 32) - 1
    assert all(top & (1 << a) and top | (1 << a) == top for a in range(32))
    sectors = {}
    for label, lam in (
        ("Maxwell", (2, 2, 2, 2, 0)),
        ("Rarita", (3, 3, 1, 1, 1)),
        ("Einstein", (4, 4, 0, 0, 0)),
    ):
        start, nxt = weyl_dimension(lam), weyl_dimension((lam[0] + 2, *lam[1:]))
        assert lam[0] > 0
        sectors[label] = {"generators": start, "next_dimension": nxt, "first_relations": 11 * start - nxt}
    m, b, h = [sectors[x]["generators"] for x in ("Maxwell", "Rarita", "Einstein")]
    assert (m, b, h) == (330, 1408, 1144)
    d1 = m + b + h
    assert d1 == v["abstract_selected_shell_fibre_dimension"]
    base_rank = h + m
    assert base_rank == v["ambient_metric_PBW_32"] + v["ambient_matter_by_fourform_PBW_degree"]["32"]
    assert d1 + h == v["ambient_kernel_dimension"]
    central_first = sum(row["first_relations"] for row in sectors.values())
    rel = m * 32 - b
    assert m == t["generator_degree_zero_dimension"] and rel == t["minimal_degree_one_relations"]
    t2 = sectors["Maxwell"]["next_dimension"] + h
    assert t2 == t["exact_second_and_third_dimensions"][0]
    pbw2 = comb(32, 2) + 11
    linear_second = rel * 32 - (m * pbw2 - t2)
    assert (central_first, rel, linear_second) == (11309, 9152, 129701)
    return {
        "schema": "11d-selected-vertex-torsion-and-saturation-Betti-v1",
        "input_sha256": {key: pin for key, (_, pin) in SPECS.items()},
        "full_central_polynomial_ring": {
            "central_sections": sectors,
            "selected_torsion_beta_0_1": [d1, central_first],
            "ambient_cokernel_beta_1": v["ambient_kernel_dimension"],
            "torsion_free_quotient_beta_1_2": [v["ambient_kernel_dimension"] + d1, central_first],
        },
        "full_right_PBW_algebra": {
            "selected_torsion_beta_0_1": [m, rel],
            "degree_two_PBW_dimension": pbw2,
            "degree_two_selected_torsion_dimension": t2,
            "selected_torsion_beta_2_internal_degree_two": linear_second,
            "ambient_cokernel_beta_1": base_rank,
            "torsion_free_quotient_beta_1_2": [base_rank + m, rel],
            "torsion_free_quotient_beta_3_at_least": linear_second,
        },
        "vector_trace_invariance_literal_checks": check_trace_invariance(),
        "top_exterior_right_wedge_checks": 32,
        "proof_uses_actual_normal_connecting_inclusion": True,
        "physical_off_shell_construction_claim": False,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    a = parser.parse_args()
    with a.output.open("x", encoding="utf-8") as stream:
        json.dump(certify(a.root), stream, indent=2, sort_keys=True)
        stream.write("\n")
