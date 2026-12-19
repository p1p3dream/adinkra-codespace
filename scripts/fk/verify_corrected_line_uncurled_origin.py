#!/usr/bin/env python3
"""Verify the constant algebra in the joint uncurled origin exclusion."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
import json
from pathlib import Path

from verify_descendant_reduced_null_physical import build_reverse

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "results/fk_eq40_20261031"
ORIGIN = RESULTS / "physical-fk-corrected-line-origin-flux-20261119"
GAMMA_FILE = (RESULTS / "physical-fk-unchanged-descendant-prolongation-20261119"
              / "global-translation-20261119.json")
CHARGE_FILE = (RESULTS / "physical-fk-pure-primitive-source-20261119"
               / "null-clifford-section-complete-fixture.json")
AXES = tuple(range(11))
SPINS = tuple(range(32))
V = 10


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def act(gamma, word, spin):
    sign = 1
    for axis in reversed(word):
        spin, s = gamma[axis][spin]
        sign *= s
    return spin, sign


def increment(out, idx, val):
    value = out.get(idx, 0) + val
    if value:
        out[idx] = value
    else:
        out.pop(idx, None)


def flux(gamma, axes, contraction=3):
    out = {}
    for spin in SPINS:
        dest, sign = act(gamma, (V, *axes), spin)
        increment(out, (spin, dest), -sign)
        if V in axes:
            j = axes.index(V)
            dest, sign = act(gamma, axes[:j] + axes[j+1:], spin)
            increment(out, (spin, dest), contraction * (-1)**j * sign)
    return out


def verify():
    gamma = json.loads(GAMMA_FILE.read_text())["gamma_columns"]
    charge_fixture = json.loads(CHARGE_FILE.read_text())
    assert gamma == charge_fixture["gamma_columns"]
    charge = charge_fixture["C_inverse_columns"]
    for matrix in [*gamma, charge]:
        assert sorted(dest for dest, _ in matrix) == list(SPINS)
        assert all(sign in (-1, 1) for _, sign in matrix)

    for a, b, s in product(AXES, AXES, SPINS):
        bracket = {}
        for pair in ((a, b), (b, a)):
            dest, sign = act(gamma, pair, s)
            increment(bracket, dest, sign)
        assert bracket == ({s: (-2 if a == 0 else 2)} if a == b else {})
    for a in AXES:
        # Same invertibility as C Gamma_a. Using C inverse here gives a
        # direct signed permutation from the pinned charge fixture.
        diag = [charge[dest][0] for dest, _ in gamma[a]]
        assert sorted(diag) == list(SPINS)

    foursets = list(combinations(AXES, 4))
    columns = {axes: flux(gamma, axes) for axes in foursets}
    diagonals = Counter()
    off_diagonals = 0
    for idx, a in enumerate(foursets):
        left = columns[a]
        assert len(left) == 32
        di = sum(v*v for v in left.values())
        assert di == (128 if V in a else 32)
        diagonals[di] += 1
        for b in foursets[:idx]:
            right = columns[b]
            assert sum(value*right.get(k, 0) for k, value in left.items()) == 0
            off_diagonals += 1
    assert diagonals == {32: 210, 128: 120}
    assert all(bool(flux(gamma, a, 1)) == (V not in a) for a in foursets)

    # Compare against the separately used radiation-gauge reverse operator
    # on the entire null flux fibre, G=(e^0+e^1) wedge A. Here mu is spacelike.
    triples = list(combinations(range(2, 11), 3))
    pairs = list(combinations_with_replacement(range(2, 11), 2))
    _, old_flux = build_reverse(gamma, [sum(1 << a for a in j) for j in triples], pairs)
    for j, triple in enumerate(triples):
        z0, z1 = (columns[(k, *triple)] for k in (0, 1))
        for s, t in product(SPINS, SPINS):
            numerator = z0.get((s, t), 0) + z1.get((s, t), 0)
            assert old_flux[s].get(((V-1)*32+t, j), 0) == Fraction(numerator, 12)

    gauge_factor_checks = 0
    for (a, b), mu, r in product(combinations(AXES, 2), AXES, AXES):
        z = {}
        # Coefficients of p_b h_(mu,a) - p_a h_(mu,b)
        # - p_mu (p_b xi_a - p_a xi_b) for xi=e_r.
        for i, j, label, sign in (
            (b, mu, a, 1), (b, a, mu, 1), (a, mu, b, -1),
            (a, b, mu, -1), (mu, b, a, -1), (mu, a, b, 1),
        ):
            if r == label:
                increment(z, tuple(sorted((i, j))), sign)
        assert not z
        gauge_factor_checks += 1

    origin_receipt = ORIGIN / "sealed.json"
    previous = json.loads(origin_receipt.read_text())
    origin = previous["literal_origin_witness"]
    assert origin["ordinary_Riemann_zero_with_polynomial_conformal_compensation"]
    assert origin["G4_order"] == 3 and origin["G4_origin_output_mask"] == (1 << 32)-1
    assert origin["G4_projection_residue_after_source_product"] == [199296, 0]
    return {
        "schema": "physical-fk-corrected-line-uncurled-origin-v1",
        "scope": "Constant identities for the joint uncurled relations in the actual ordinary gauge quotient on uniform PBW origin jets",
        "momentum_ring_proof": "See docs/physical-fk-corrected-line-uncurled-origin-20261119.md",
        "clifford_basis_pair_actions_verified": len(AXES)**2*len(SPINS),
        "invertible_charge_metric_blocks": len(AXES),
        "symmetric_frame_connection_gradient_factor_coefficients": gauge_factor_checks,
        "reverse_flux_spacelike_axis": V,
        "reverse_flux_integer_normalization": "-Gamma_v Gamma(G4) + 3 Gamma(i_v G4)",
        "reverse_flux_gram_diagonal_histogram": dict(sorted(diagonals.items())),
        "reverse_flux_gram_zero_strict_lower_entries": off_diagonals,
        "reverse_flux_exact_rank_in_characteristic_zero": len(foursets),
        "mutation_contraction_coefficient_plus_one_rank": diagonals[32],
        "matched_null_reverse_fibre_coefficient_entries": len(triples)*len(SPINS)**2,
        "literal_curvature_only_counterexample_ruled_out_if_joint_uncurled_pair_imposed": True,
        "input_sha256": {str(p.relative_to(ROOT)): digest(p) for p in (
            GAMMA_FILE, CHARGE_FILE, origin_receipt,
            Path(__file__).with_name("verify_descendant_reduced_null_physical.py"),
        )},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    out = json.dumps(verify(), indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.write_text(out)
    else:
        print(out, end="")
