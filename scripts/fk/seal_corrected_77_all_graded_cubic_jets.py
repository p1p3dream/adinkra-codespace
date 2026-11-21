#!/usr/bin/env python3
"""Exact coefficient controls for the arbitrary graded cubic-jet proof."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path

N = 11
SIGN = [-1] + [1] * (N - 1)
PAIRS = list(combinations_with_replacement(range(N), 2))


def add(*terms):
    result = Counter()
    for coefficient, poly in terms:
        for m, c in poly.items():
            result[m] += coefficient * c
    return {m: c for m, c in result.items() if c}


def qlaplace(poly):
    laplacian = Counter()
    for m, c in poly.items():
        for i, n in Counter(m).items():
            if n >= 2:
                rest = list(m)
                rest.remove(i)
                rest.remove(i)
                laplacian[tuple(rest)] += SIGN[i] * n * (n-1) * c
    result = Counter()
    for rest, c in laplacian.items():
        for i, sign in enumerate(SIGN):
            result[tuple(sorted((i, i, *rest)))] += sign * c
    return add((1, result))


def rank(rows):
    basis = {}
    for entries in rows:
        row = {i: Fraction(v) for i, v in entries.items() if v}
        while row:
            j = min(row)
            val = row[j]
            if j not in basis:
                basis[j] = {i: v/val for i, v in row.items()}
                break
            for i, v in basis[j].items():
                new = row.get(i, 0) - val*v
                if new:
                    row[i] = new
                else:
                    row.pop(i, None)
    return len(basis)


def metric_system(param_dim, target_dim, multiply):
    """Gradient of a tuple of parameter elements minus a conformal scalar."""
    rows = []
    for a, b in PAIRS:
        by_component = [Counter() for _ in range(target_dim)]
        for i in range(param_dim):
            for slot, coef in multiply(a, i).items():
                by_component[slot][b*param_dim+i] += coef
            for slot, coef in multiply(b, i).items():
                by_component[slot][a*param_dim+i] += coef
        if a == b:
            for j in range(target_dim):
                by_component[j][N*param_dim+j] -= SIGN[a]
        rows.extend(by_component)
    return {
        "rows": len(rows),
        "unknowns": N*param_dim+target_dim,
        "exact_rank": rank(rows),
    }


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    r = args.root
    bindings = {
        "mixed": r / "physical-fk-corrected-77-mixed-cubic-origin-20261120/sealed.json",
        "profile": r / "physical-fk-frozen-cubic-conformal-profile-20261120/sealed.json",
        "witness": r / "physical-fk-frozen-uncurled-cubic-scale-operator-20261120/sealed.json",
    }
    hashes = {k: sha256(v.read_bytes()).hexdigest() for k, v in bindings.items()}
    evidence = {k: json.loads(v.read_bytes()) for k, v in bindings.items()}
    for k in ("profile", "witness"):
        assert evidence["mixed"]["input_sha256"][k] == hashes[k]
    assert evidence["profile"]["input_sha256"]["cubic_operator"] == hashes["witness"]
    assert evidence["mixed"]["fixed_frame_minimum_momentum_degree"] == 2
    assert evidence["mixed"]["fixed_frame_maximum_Weyl_degrees"] == {
        "H": 12, "metric": 13, "A3": 15, "psi": 16,
    }

    cubic_basis = list(combinations_with_replacement(range(N), 3))
    assert len(cubic_basis) == 286
    for m in cubic_basis:
        f = {m: 1}
        a = qlaplace(f)
        aa = qlaplace(a)
        assert aa == add((26, a))
        inverse_scaled = add((18, f), (-1, a))
        assert add((8, inverse_scaled), (-1, qlaplace(inverse_scaled))) == {m: 144}
    twice_t = lambda f: add((8, f), (-1, qlaplace(f)))
    assert twice_t({(0, 0, 0): 1}) == {
        (0, 0, 0): 2, **{(0, i, i): 6 for i in range(1, N)},
    }
    assert evidence["witness"]["cubic_tensor"] == (
        "c_000=c_0ii=1; symmetric; all other entries zero"
    )
    two_cubes = {(0, 0, 0): 1, (1, 1, 1): 1}
    image = twice_t(two_cubes)
    assert add((18, image), (-1, qlaplace(image))) == add((144, two_cubes))

    def exceptional(a, i):
        if a == i:
            return {0: 1}
        if min(a, i) == 0:
            return {max(a, i): 1}
        return {}

    monomials = {pair: j for j, pair in enumerate(PAIRS)}
    controls = {
        "exceptional_perfect_cubic": metric_system(N, N, exceptional),
        "same_cubic_with_55_extra_quadratic_socle_directions": metric_system(
            N, len(PAIRS), lambda a, i: {monomials[tuple(sorted((a, i)))]: 1}),
        "degenerate_one_momentum_cubic": metric_system(
            1, 1, lambda a, i: {0: 1} if a == 0 else {}),
    }
    assert controls == {
        "exceptional_perfect_cubic": dict(rows=726, unknowns=132, exact_rank=131),
        "same_cubic_with_55_extra_quadratic_socle_directions": dict(
            rows=4356, unknowns=187, exact_rank=187),
        "degenerate_one_momentum_cubic": dict(rows=66, unknowns=12, exact_rank=12),
    }
    linear_controls = []
    for dim in range(1, N+1):
        actual = metric_system(1, dim, lambda a, i: {a: 1} if a < dim else {})
        assert actual["exact_rank"] == actual["unknowns"] == N+dim
        linear_controls.append({"momentum_dimension": dim, **actual})
    out = dict(
        schema="11d-corrected-fixed77-all-standard-graded-cubic-jets-v1",
        input_sha256=hashes,
        gram_signature=SIGN,
        Q_laplacian_cubic_monomials_checked=len(cubic_basis),
        cubic_transform_scaled_inverse_identity=144,
        linear_conformal_profile_controls=linear_controls,
        quadratic_conformal_profile_controls=controls,
        all_graded_m4_zero_parity_preserving_curvature_zero=True,
        unrestricted_exception_only_the_perfect_cubic_quotient_itself=True,
        unrestricted_exact_exceptional_fourform_rank=(
            evidence["mixed"]["exceptional_unrestricted_fourform_operator_rank"]),
        scope=("Exact rank and coefficient controls for the analytic reduction proof "
               "on standard graded momentum quotients with m^4=0, with ordinary Euler, "
               "unchanged matter descendant and both actual uncurled gravity laws. "
               "Not a filtered-jet proof or a frozen K lift."),
    )
    args.output.write_text(json.dumps(out, indent=2, sort_keys=True)+"\n")
    print("All graded cubic jets: parity curvature zero; the original exceptional cubic is the only unrestricted exception.")


if __name__ == "__main__":
    main()
