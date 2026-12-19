#!/usr/bin/env python3
"""Authenticate the selected simple fibre and check the global radical factorization."""

import argparse
import json
from itertools import combinations_with_replacement
from math import comb
from pathlib import Path

from seal_frozen_ordinary_projective_locus import rank_q, read


def bracket_factorization(coeff):
    n = 32
    d = 11
    assert len(coeff) == n
    assert all(len(row) == n and all(len(c) == d for c in row) for row in coeff)
    assert all(coeff[a][b] == coeff[b][a] for a in range(n) for b in range(n))
    assert all(coeff[a][b][0] == int(a == b) for a in range(n) for b in range(n))
    mats = [tuple(tuple(coefficient[j] for coefficient in row) for row in coeff)
            for j in range(d)]
    other = [tuple(tuple((1 if j == 0 else -1) * value for value in row) for row in m)
             for j, m in enumerate(mats)]

    def entry(left, right, a, b):
        return sum(left[a][k] * right[k][b] for k in range(n))

    entries = 0
    for left, right in ((mats, other), (other, mats)):
        for j, k in combinations_with_replacement(range(d), 2):
            for a in range(n):
                for b in range(n):
                    value = entry(left[j], right[k], a, b)
                    if j != k:
                        value += entry(left[k], right[j], a, b)
                    wanted = (1 if j == 0 else -1) if a == b and j == k else 0
                    assert value == wanted, (j, k, a, b, value, wanted)
                    entries += 1
    return entries


def run(base):
    specs = {
        "translation": (
            base.parent / "physical-fk-unchanged-descendant-prolongation-20261119"
            / "global-translation-20261119.json",
            "a53d22f86dad4833e72c30563a72b866610eb5cd0e58760b97a8bccf3c7c5be4",
        ),
        "radical_extension": (
            base / "frozen-physical-null-radical-extension.json",
            "b148e30eb7c9f1f74bba294c633fccbf4f2744da2d4ba2d4f65732d5342829d1",
        ),
        "top_volume_readout": (
            base / "frozen-null-top-volume-readout-20261119" / "sealed.json",
            "3944894e78e0fb647bc3ba8ce638205cb8d6a40068da39a53cf3735881fbd35b",
        ),
        "minimal_charge_presentation": (
            base / "frozen-selected-shell-right-presentation-20261119" / "sealed.json",
            "5b92c177a54efc913cffac8f9ad2020266f2ebd40248992b9f560453f2ee8aee",
        ),
    }
    data = {k: read(path, pin) for k, (path, pin) in specs.items()}
    coeff = data["translation"]["translation_i_coefficients"]
    checks = bracket_factorization(coeff)
    assert checks == 2 * 66 * 32 ** 2
    for a in [1, -1]:
        # B and B^- at the exact null section p0=1, p1=1.
        assert rank_q([[c[0] + a * c[1] for c in row] for row in coeff]) == 16
    plus = [a for a in range(32) if coeff[a][a][1] == 1]
    minus = [a for a in range(32) if coeff[a][a][1] == -1]
    assert len(plus) == len(minus) == 16
    assert all(coeff[a][b][1] == 0 for a in range(32) for b in range(32) if a != b)
    assert all(coeff[a][b] == [int(a == b), int(a == b)] + [0] * 9
               for a in plus for b in plus)
    degree = len(plus)
    polynomial_span = comb(degree + 10, 10) - comb(degree + 8, 10)
    harmonic_coefficients = [2 * r * (2 * (degree - 2 * r) + 11 + 2 * r - 2)
                             for r in range(1, degree // 2 + 1)]
    assert polynomial_span == 3350479
    assert all(x > 0 for x in harmonic_coefficients)

    # A symmetric mutation keeps matrix symmetry and the p0 normalization,
    # but must fail the mixed-axis or square identity itself.
    bad = json.loads(json.dumps(coeff))
    bad[0][0][1] += 1
    try:
        bracket_factorization(bad)
    except AssertionError:
        pass
    else:
        raise AssertionError("changed spatial charge bracket was accepted")

    rad = data["radical_extension"]
    top = data["top_volume_readout"]
    presentation = data["minimal_charge_presentation"]
    readout = top["readout_ranks"]
    sections = [readout[s] for s in ("metric", "fourform", "rarita")]
    assert sections == [44, 84, 128]
    assert sum(sections) == readout["all"] == top["exact_full_readout_characteristic_zero_rank"]
    assert top["global_exact_shell_top_volume_isomorphism_to_ordinary_Euler_curvature_module"]
    rank = rad["physical_simple_right_active_module_dimension"]
    assert rank == sum(sections) == 2 ** 8
    assert presentation["generator_degree_zero_dimension"] == 330
    assert presentation["minimal_degree_one_relations"] == 9152
    return dict(
        schema="11d-selected-shell-right-PBW-commutant-inputs-v1",
        scope="Selected physical curvature target on the exact shell, not the full off-shell source",
        q_normalization="p_0^2-sum_{j=1}^{10}p_j^2",
        polynomial_bracket_factorization_coefficients_checked=checks,
        normalized_null_rank_B_and_B_complement=[16, 16],
        literal_active_chart={
            "pinned_denominator": "p_0+p_1",
            "active_charge_ordinals": plus,
            "complement_charge_ordinals": minus,
            "Gram_linear_coefficient_checks": len(plus) ** 2 * 11,
            "nondegenerate_Clifford_monomials": 2 ** len(plus),
        },
        uniform_vertex_bound={
            "exponent_at_most": degree,
            "central_shell_degree_dimension": polynomial_span,
            "harmonic_divisibility_test_coefficients": harmonic_coefficients,
            "sharp_exponent_claim": False,
        },
        symmetric_spatial_bracket_mutation_detected=True,
        literal_sector_ranks=dict(zip(("Einstein", "Maxwell", "Rarita"), sections, strict=True)),
        generic_central_rank=rank,
        generic_active_Clifford_algebra_dimension=rank ** 2,
        minimal_right_charge_generators=presentation["generator_degree_zero_dimension"],
        minimal_one_charge_relations=presentation["minimal_degree_one_relations"],
        input_sha256={k: pin for k, (_, pin) in specs.items()},
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("base", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    args.output.write_text(json.dumps(run(args.base), indent=2, sort_keys=True) + "\n")
