#!/usr/bin/env python3
"""Check literal algebraic normal transport and the global S0 dressing bound."""

import argparse
import json
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np

from seal_frozen_ordinary_projective_locus import read


def check_lorentz_transport(data):
    n = 32
    eye = np.eye(n, dtype=np.int64)
    g = np.zeros((11, n, n), dtype=np.int64)
    for m, columns in zip(g, data["gamma_columns"], strict=True):
        for a, (b, s) in enumerate(columns):
            m[b, a] = s
    c = g[0].copy()
    # The literal bracket uses momentum coordinates with the temporal
    # gamma lowered, so use those gamma matrices throughout transport.
    g[0] *= -1
    bracket = np.moveaxis(np.array(data["translation_i_coefficients"], dtype=np.int64), 2, 0)
    assert np.array_equal(bracket, c @ g)
    # The actual gamma matrices square with signature (-,+,...,+).
    # Multiplication by i changes to the convention Q=p0^2-sum(pj^2).
    for j, k in combinations_with_replacement(range(11), 2):
        assert np.array_equal(g[j] @ g[k] + g[k] @ g[j],
                              (2 if j else -2) * eye if j == k else 0 * eye)
    u, v = g[0] + g[1], g[0] - g[1]  # the gamma matrices without the common i
    assert not (u @ u).any() and not (v @ v).any()
    e4, f4 = -u @ v, -v @ u
    assert np.array_equal(e4 + f4, 4 * eye)
    assert np.array_equal(e4 @ e4, 4 * e4) and np.array_equal(f4 @ f4, 4 * f4)
    assert not (e4 @ f4).any() and not (f4 @ e4).any()
    assert np.array_equal(e4 @ u, 4 * u) and np.array_equal(u @ f4, 4 * u)
    assert np.array_equal(f4 @ v, 4 * v) and np.array_equal(v @ e4, 4 * v)
    assert all(np.array_equal(e4 @ z, z @ e4) for z in g[2:])
    assert int(np.trace(e4)) == int(np.trace(f4)) == 4 * 16
    assert np.array_equal(e4.T @ c, c @ f4)
    assert np.array_equal(f4.T @ c, c @ e4)

    # The spin lift of the null rotation is 1+X, X= -c(v)c(w)/4,
    # or X=(v without i)(w without i)/4. Check every coefficient of
    # (1+X)Y(1-X)=Y+[X,Y]-XYX for the vector representation.
    x4 = [v @ z for z in g[2:]]
    second = 0
    transports = [u, v, *g[2:]]
    for j, xj in enumerate(x4):
        assert not (xj @ xj).any()
        assert np.array_equal(xj @ e4, 4 * xj)
        assert np.array_equal(f4 @ xj, 4 * xj)
        assert not (e4 @ xj).any() and not (xj @ f4).any()
        assert not (xj.T @ c + c @ xj).any()
        for a, y in enumerate(transports):
            wanted = 4 * g[j + 2] if a == 0 else 2 * v if a == j + 2 else 0 * eye
            assert np.array_equal(xj @ y - y @ xj, wanted)
            for k in range(j, len(x4)):
                xk = x4[k]
                got = -xj @ y @ xk
                if j != k:
                    got = got - xk @ y @ xj
                wanted = 4 * v if j == k and a == 0 else 0 * eye
                assert np.array_equal(got, wanted)
                second += 1
    return {"gamma_anticommutators": 66, "null_rotation_linear_matrices": 9 * 11,
            "null_rotation_quadratic_matrices": second,
            "boost_spin_projectors_ranks": [16, 16],
            "literal_bracket_gamma_coefficients": 11 * n * n,
            "charge_pairing_checks_for_boost_and_rotation": 2 + len(x4)}


def run(base):
    normal = base / "frozen-selected-S0-full-normal-20261119"
    specs = {
        "translation": (
            base.parent / "physical-fk-unchanged-descendant-prolongation-20261119"
            / "global-translation-20261119.json",
            "a53d22f86dad4833e72c30563a72b866610eb5cd0e58760b97a8bccf3c7c5be4",
        ),
        "normal_witness": (
            normal / "full-normal-S0.json",
            "e20e4d66ce8b7c630057af1ca1f363e09194daa8906c4f11a04ad0cc316d7433",
        ),
        "full_spinor_residual": (
            normal / "full-spinor-residual.json",
            "fd9ad5f140566b8c1b89b6edb6020a98fe70285d6faa4d51d570c4014073a7ec",
        ),
        "charge_presentation": (
            base / "frozen-selected-shell-right-presentation-20261119" / "sealed.json",
            "5b92c177a54efc913cffac8f9ad2020266f2ebd40248992b9f560453f2ee8aee",
        ),
        "simple_target": (
            base / "frozen-physical-null-radical-extension.json",
            "b148e30eb7c9f1f74bba294c633fccbf4f2744da2d4ba2d4f65732d5342829d1",
        ),
    }
    data = {k: read(path, pin) for k, (path, pin) in specs.items()}
    exact = check_lorentz_transport(data["translation"])
    w, r = data["normal_witness"], data["full_spinor_residual"]
    assert r["witness_sha256"] == specs["normal_witness"][1]
    assert r["spinor_components"] == 32 and r["exact_nonzero_rows"] == 0
    assert r["union_gaussian_rows"] == 273587
    assert w["first_coefficient_normalized"] and w["witness"][0] == [0, "1", "0"]
    degree = max(w["basis_map"][i][0] for i, _, _ in w["witness"])
    assert degree == 3
    generator_degree, spin_rank = 36, 32
    assert data["charge_presentation"]["generator_degree_zero_dimension"] == 330
    assert data["simple_target"]["physical_simple_right_active_module_dimension"] == 256
    # Count in powers of tau, tau^2=a. The combined forward/inverse vector
    # transformations have rank-one pole parts even on exterior forms.
    # Each combined spin transformation has only a simple tau pole and
    # determinant one. Exterior duality gives the complementary-degree bound.
    def spin_pole(g):
        return min(g, spin_rank - g)

    inverse = {
        g: (generator_degree - g) + 2 + spin_pole(g)
        for g in range(spin_rank + 1) if (generator_degree - g) % 2 == 0
    }
    forward = {g: 2 + spin_pole(g) for g in range(spin_rank + 1)}
    bound = max(inverse.values()) + max(forward.values())
    assert max(inverse.values()) == 38 and max(forward.values()) == 18
    assert bound == 56
    return dict(
        schema="11d-selected-S0-punctured-global-lift-transport-data-v1",
        scope="Retained S0, ordinary four-form Bianchi only; not unchanged coupled off-shell F",
        input_sha256={k: pin for k, (_, pin) in specs.items()},
        transport_checks=exact,
        source_normal_degree=degree,
        source_normal_spinor_rows=r["union_gaussian_rows"],
        physical_right_module_dimension=256,
        homogeneity_for_fourform_right_generators=generator_degree,
        chart_a="(p0+p1)/2",
        inverse_input_retraction_and_transport_poles_in_tau=inverse,
        forward_output_transport_poles_in_tau=forward,
        upper_bound_on_origin_ideal_exponent=bound // 2,
        undressed_vertex_lift_claim=False,
        coupled_gravitino_metric_lift_claim=False,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("base", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    args.output.write_text(json.dumps(run(args.base), indent=2, sort_keys=True) + "\n")
