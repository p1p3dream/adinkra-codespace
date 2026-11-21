#!/usr/bin/env python3
"""Replay the full null reduction at the coefficient level, including the socle lift."""
import argparse
from fractions import Fraction as Q
import hashlib
from itertools import combinations
import json
from pathlib import Path

from check_frozen_flat_a3_injectivity import (
    PIN, S, accum, axpy, exterior_gamma, spin_on_values,
)

TRANSVERSE = tuple(range(2, 11))
P = (1, 1) + (0,) * 9
N = (Q(-1, 2), Q(1, 2)) + (0,) * 9


def scale(v, c):
    return {k: x * c for k, x in v.items() if x * c}


def wedge(p, v, contract=False):
    out = {}
    for (m, s), x in v.items():
        for a, y in enumerate(p):
            b = 1 << a
            if not y or bool(m & b) != contract:
                continue
            sign = (-1) ** ((m & (b - 1)).bit_count())
            if contract and a == 0:
                sign = -sign
            accum(out, (m ^ b, s), x * y * sign)
    return out


def verify(g, translation, momentum_scale=1):
    assert momentum_scale
    p_scaled = tuple(momentum_scale*x for x in P)
    n_scaled = tuple(Q(x)/momentum_scale for x in N)
    def slash(p, v):
        out = {}
        for a, x in enumerate(p):
            if x:
                axpy(out, spin_on_values(v, g[a]), x)
        return out

    Pslash = lambda v: slash(p_scaled, v)
    Nslash = lambda v: slash(n_scaled, v)
    A = lambda v: scale(Pslash(Nslash(v)), Q(1, 2))
    T = lambda v: exterior_gamma(g, v)
    W = lambda v: exterior_gamma(g, v, wedge=True)
    T9 = lambda v: exterior_gamma(g, v, axes=TRANSVERSE)
    W9 = lambda v: exterior_gamma(g, v, wedge=True, axes=TRANSVERSE)
    E = lambda v: wedge(p_scaled, v)

    def spin_unit(s):
        return {(0, s): 1}

    def shifted(v, bitmask):
        return {(m | bitmask, s): x for (m, s), x in v.items()}

    def psi_lift(t2):
        # Inverse of T^2 W^2 on spinor-valued one-forms, up to the
        # common nonzero normalization of psi.
        return axpy(scale(t2, 15), W(T(t2)), -1)

    for s in range(S):
        q = spin_unit(s)
        assert not Pslash(Pslash(q))
        assert not Nslash(Nslash(q))
        assert axpy(Pslash(Nslash(q)), Nslash(Pslash(q))) == scale(q, 2)
        bracket = {(0, a): v for a in range(S)
                   if (v := sum(x*y for x,y in zip(translation[a][s],p_scaled,strict=True)))}
        assert bracket == scale(A(q), 2*momentum_scale)
    assert sum(A(spin_unit(s)).get((0, s), 0) for s in range(S)) == 16

    # Verify the null volume contraction formula directly. In addition,
    # reconstruct the Rarita curl from its proposed reduced row conditions.
    reps = [(0, j) for j in TRANSVERSE] + list(combinations(TRANSVERSE, 2))
    for i, j in reps:
        for s in range(S):
            if i == 0:
                x = shifted(spin_unit(s), 1 << j)
                b2 = wedge(n_scaled, x)
                xa = A(x)
                xr = axpy(dict(x), xa, -1)
                py = {}
            else:
                b2 = shifted(spin_unit(s), (1 << i) | (1 << j))
                xa, xr = {}, {}
                py = Pslash(T9(b2))
            ct = T(T(E(b2)))
            left = scale(wedge(p_scaled, b2, True), 2)
            axpy(left, Pslash(T(b2)), -2)
            axpy(left, E(T(T(b2))))
            assert left == ct

            # Once conditioned on zero null-connection radical component
            # xr, the proposed second residual is py+xa-W9(T9(xa)).
            # The actual curl splits as an injective radical contribution
            # of xr and a transverse active invertible transform of this
            # residual. Check those statements below.
            psi = psi_lift(ct)
            psi_r = axpy(dict(psi), A(psi), -1)
            psi_r_cut = {k:x for k,x in psi_r.items() if k[0] >= 4}
            assert psi_r_cut == axpy(scale(xr, 30), W9(T9(xr)), -6)
            if xr:
                # Check the complementary active input to this basis
                # element separately; the radical part is only the
                # first gate, not a claimed kernel element.
                bit = 1 << j
                b2 = wedge(n_scaled, A(shifted(spin_unit(s), bit)))
                ct = T(T(E(b2)))
                psi = psi_lift(ct)
            reduced = axpy(axpy(dict(py), xa), W9(T9(xa)), -1)
            # On the space xr=0 the literal E psi requires only the
            # transverse active psi. The apparent n component vanishes.
            assert not wedge(p_scaled, psi, True)
            transverse = {k:x for k,x in psi.items() if k[0] >= 4}
            want = scale(reduced, -30)
            axpy(want, W9(T9(reduced)), 3)
            assert transverse == want, (i, j, s, transverse, want)

    # The null radical-to-top map is the transverse trace T9 after
    # identifying the 16 independent radical directions with the active
    # spinor by P. Its right inverse is W9 (7I+W9 T9)^-1.
    for i in TRANSVERSE:
        for s in range(S):
            v = A(shifted(spin_unit(s), 1 << i))
            image = T9(W9(v))
            assert image == axpy(scale(v, 7), W9(T9(v)))
            # 112 * (7I+W9 T9)^-1 from (W9 T9)^2=9(W9 T9).
            assert T9(W9(axpy(scale(v, 16), W9(T9(v)), -1))) == scale(v, 112)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("fixture", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--ray-scales", type=int, nargs="+")
    a = p.parse_args()
    raw = a.fixture.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == PIN
    data = json.loads(raw)
    g = [tuple(map(tuple, k)) for k in data["gamma_columns"]]
    if a.ray_scales is not None:
        assert all(a.ray_scales) and len(set(a.ray_scales))==len(a.ray_scales)
        for t in a.ray_scales:
            verify(g,data["translation_i_coefficients"],t)
        out = dict(fixture_sha256=PIN,scale_checks=a.ray_scales,literal_reduction_checks_per_scale=1440,
                   exact_ray_identity_and_active_projector_verified=True)
        a.output.write_text(json.dumps(out,indent=2,sort_keys=True)+"\n")
        return
    verify(g, data["translation_i_coefficients"])
    active_dim = 2**16
    out = {
        "schema": "11d-frozen-null-flat-matter-radical-socle-v1",
        "fixture_sha256": PIN,
        "literal_null_chart": [1, 1] + [0]*9,
        "null_active_rank": 16,
        "null_reduction_spinor_twoform_coordinate_checks": 45*32,
        "transverse_trace_right_inverse_checks": 9*32,
        "active_regular_Clifford_dimension": active_dim,
        "radical_degree_16_flat_A3_dimension": 36*active_dim,
        "radical_degrees_15_and_16_flat_A3_dimension": (36+36*16-9*16+9)*active_dim,
        "scope": "Matter potential map at the pinned null momentum, not a frozen-source lift",
    }
    a.output.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out))


if __name__ == "__main__":
    main()
