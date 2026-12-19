#!/usr/bin/env python3
"""Check literal Clifford identities and carrier ranks for the frozen local obstruction."""

import argparse
import json
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from pathlib import Path


def read(path, pin):
    data = path.read_bytes()
    assert sha256(data).hexdigest() == pin, path
    return json.loads(data)


def multiply(left, right):
    return tuple((left[k][0], v * left[k][1]) for k, v in right)


def negative(matrix):
    return tuple((k, -v) for k, v in matrix)


def rank_q(matrix):
    work = [list(map(Fraction, row)) for row in matrix]
    rank = 0
    for c in range(len(work[0])):
        pivot = next((j for j in range(rank, len(work)) if work[j][c]), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        for j in range(rank + 1, len(work)):
            if work[j][c]:
                scale = work[j][c] / work[rank][c]
                for k in range(c, len(work[0])):
                    work[j][k] -= scale * work[rank][k]
        rank += 1
    return rank


def run(base):
    parent = base.parent
    files = {
        "translation": (
            parent / "physical-fk-unchanged-descendant-prolongation-20261119"
            / "global-translation-20261119.json",
            "a53d22f86dad4833e72c30563a72b866610eb5cd0e58760b97a8bccf3c7c5be4",
        ),
        "null": (
            base / "frozen-flat-A3-null-socle.json",
            "36f7164ebdd034be9ca7044061ecdbf49ac0c31e779bfe54f58d7d0cbc733d19",
        ),
        "saturation": (
            base / "frozen-ordinary-q-saturated-kernel-20261120" / "exact.json",
            "c65765ea2ede67295aece27e082e9830953d4067f9f999b2338164f5ed6a3d82",
        ),
        "characters": (
            base / "frozen-timelike-complete-ordinary-image-quotient-characters.json",
            "8de139aefb8b079fbe53f50d59a1a0ee33aeef0910681eab32255e19625a9b63",
        ),
    }
    data = {k: read(path, pin) for k, (path, pin) in files.items()}
    translation, null, saturation, chars = (
        data[k] for k in ("translation", "null", "saturation", "characters")
    )
    assert null["fixture_sha256"] == files["translation"][1]
    assert saturation["input_sha256"][files["characters"][0].name] == files["characters"][1]

    n = 32
    coeff = translation["translation_i_coefficients"]
    assert len(coeff) == n
    assert all(len(row) == n and all(len(c) == 11 for c in row) for row in coeff)
    assert all(coeff[a][b] == coeff[b][a] for a in range(n) for b in range(n))
    assert all(coeff[a][b][0] == int(a == b) for a in range(n) for b in range(n))
    identity = tuple((k, 1) for k in range(n))
    spatial = []
    for d in range(1, 11):
        matrix = []
        for b in range(n):
            col = [(a, coeff[a][b][d]) for a in range(n) if coeff[a][b][d]]
            assert len(col) == 1 and abs(col[0][1]) == 1
            matrix.append(col[0])
        matrix = tuple(matrix)
        assert multiply(matrix, matrix) == identity
        assert sum(v for b, (a, v) in enumerate(matrix) if a == b) == 0
        spatial.append(matrix)
    for a, b in combinations(spatial, 2):
        assert multiply(a, b) == negative(multiply(b, a))

    p = null["literal_null_chart"]
    assert p[0] ** 2 == sum(v ** 2 for v in p[1:])
    active = rank_q([[sum(x * y for x, y in zip(p, c, strict=True)) for c in row]
                     for row in coeff])
    assert active == null["null_active_rank"] == 16
    radical = n - active
    null_matrix_size = 2 ** (active // 2)
    null_unit = null_matrix_size * 2 ** radical
    origin_unit = 2 ** n
    assert null_unit == 2 ** 24 and origin_unit == 2 ** 32

    nonnull_size = 2 ** (n // 2)
    assert chars["one_minimal_Clifford_module_dimension"] == nonnull_size
    assert saturation["reference_minimal_Clifford_module_dimension"] == nonnull_size
    total = 321 * nonnull_size
    im_f = chars["exact_joint_ordinary_curvature_rank_on_minimal_module"]
    im_a = saturation["reference_precursor_rank_per_minimal_Clifford_module"]
    ker_f, ker_a = total - im_f, total - im_a
    assert im_a - im_f == ker_f - ker_a == 11 * nonnull_size
    assert ker_a == saturation["reference_invisible_rank_per_minimal_Clifford_module"]
    assert ker_a * nonnull_size == saturation["exact_invisible_kernel_rank_on_regular_PBW_module"]
    assert ker_f * nonnull_size == saturation["exact_generic_ordinary_kernel_rank_on_regular_PBW_module"]
    assert im_f * nonnull_size == chars["exact_joint_ordinary_curvature_rank_on_regular_PBW_module"]
    ranks = {}
    for name, size in (("ker_A", ker_a), ("ker_F_ord", ker_f), ("im_A", im_a), ("im_F_ord", im_f)):
        dim = size * nonnull_size
        assert dim % null_unit and dim % origin_unit
        ranks[name] = dict(
            rank_on_one_nonnull_minimal_module=size,
            generic_central_rank=dim,
            residue_of_minimal_rank_mod_256=size % null_matrix_size,
            residue_of_generic_central_rank_mod_nonzero_null_projective_unit=dim % null_unit,
            residue_of_generic_central_rank_mod_origin_projective_unit=dim % origin_unit,
        )
    assert [r["residue_of_minimal_rank_mod_256"] for r in ranks.values()] == [225, 225, 31, 31]
    exponent = saturation["permitted_pole_order_in_q_at_most"]
    assert exponent == 9
    return dict(
        schema="11d-frozen-ordinary-right-pbw-projective-locus-data-v1",
        scope="Literal frozen source and ordinary extraction, not base-changed kernels or unrestricted parents",
        arithmetic={
            "spatial_Clifford_square_checks": len(spatial),
            "spatial_Clifford_anticommutator_checks": len(list(combinations(spatial, 2))),
            "defining_quadric_equation_up_to_scalar": "p_0^2-sum_{j=1}^{10}p_j^2",
            "pinned_null_rank_over_Q": active,
            "origin_active_rank": 0,
            "nonnull_minimal_Clifford_dimension": nonnull_size,
            "nonzero_null_matrix_size": null_matrix_size,
            "nonzero_null_exterior_radical_dimension": radical,
            "nonzero_null_projective_dimension_unit": null_unit,
            "origin_projective_dimension_unit": origin_unit,
        },
        actual_modules=ranks,
        annihilator_bound_from_prior_projectors={"q_power": exponent, "exact_annihilator_ideal_claim": False},
        input_sha256={k: pin for k, (_, pin) in files.items()},
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("base", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    receipt = run(args.base)
    args.output.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
