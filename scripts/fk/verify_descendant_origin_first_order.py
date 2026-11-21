#!/usr/bin/env python3
"""Exact off-Euler origin jet for the unchanged frozen matter descendant."""

import argparse
from fractions import Fraction as Q
import hashlib
from itertools import combinations
import json
from math import lcm
from pathlib import Path

from solve_descendant_prolongations import axpy
from verify_primitive_curvature_local_resolution import clifford, scaled, wedge


def verify(fixture):
    gamma = fixture["gamma_columns"]
    bracket = fixture["translation_i_coefficients"]
    # Over Q(i)[t]/(t^2) with p=t e^0, nabla_a =
    # partial_theta_a+(i/2)t theta_a. Pin its zeroth-order bracket.
    assert all(bracket[a][b][0] == int(a == b) for a in range(32) for b in range(32))
    axis0 = (1,) + (0,) * 10
    W2 = lambda x: clifford(gamma, clifford(gamma, x, True), True)
    checks = []
    for axis in range(1, 11):
        for spin in range(32):
            psi = {(1 << axis, spin): Q(1)}
            # Store the coefficient of t in both curvatures. The A potential
            # is theta-linear and only its purely spatial entries are needed.
            A = {k: c * Q(-1, 4) for k, c in W2(psi).items() if (k[0] & 1) == 0}
            G = wedge(axis0, A)
            R = wedge(axis0, psi)
            assert not wedge(axis0, G) and not wedge(axis0, R)
            # On G=t e^0 wedge A, the order-t part of nabla drops out.
            # Its theta derivative is exactly the vector of theta coefficients.
            desc = scaled(W2(R), Q(-1, 4))
            axpy(desc, G, -1)
            assert not desc
            # In any direction different from 0 and axis, the linear Rarita
            # Euler contraction reduces to the product of three gammas on spin.
            nu = next(a for a in range(1, 11) if a != axis)
            out, c = spin, 1
            for a in (axis, 0, nu):
                out, x = gamma[a][out]
                c *= x
            assert c in (-1, 1)
            checks.append({"psi_axis": axis, "psi_spinor": spin,
                           "degree_one_G_entries": len(G),
                           "degree_one_R_entries": len(R),
                           "nonzero_Euler_witness_axis": nu,
                           "Euler_witness_spinor": out,
                           "Euler_witness_sign_up_to_common_normalization": c})
    return checks



def verify_maxwell(fixture_raw, maps, axis1=0):
    """At p=t(e0+axis1*e1) mod t^3, lift by a theta-linear psi."""
    fixture = json.loads(fixture_raw)
    assert maps["fixture_sha256"] == hashlib.sha256(fixture_raw).hexdigest()
    B = fixture["translation_i_coefficient"]
    M = fixture["w2"]
    assert all(B[a][b] == B[b][a] for a in range(32) for b in range(32))
    p = (1, axis1) + (0,) * 9
    active = [i for i, mask in enumerate(fixture["forms"])
              if wedge(p, wedge(p,{(mask,0):1}),True)]
    assert len(active)==(36 if axis1 else 120)
    out = [None] * 120
    for sigma,block in enumerate(maps["first"]):
        for form in block["A3"]:
            assert out[form] is None
            L = []
            for target in block["L"]:
                L.append(next((Q(n,d) for j,n,d in target if j==form),0))
            out[form] = (sigma,L)
    assert all(x is not None for x in out)
    tested = 0
    a1_total = 0
    mu_shift = [fixture["gamma_xor"][m.bit_length()-1] for m in fixture["vectors"]]
    for base, (sigma,L) in enumerate(out):
        scale = lcm(2,*(Q(x).denominator for x in L))
        L = [int(scale*x) for x in L]
        for I in range(120):
            # X_ab = M_a L_b A_0 in the pinned sector and scaled to integers.
            X = [[0]*32 for _ in range(32)]
            for a in range(32):
                for v,c in M[I][a]:
                    mu,k = divmod(v,32)
                    b = sigma ^ k ^ mu_shift[mu]
                    X[a][b] += c*L[mu*32+b]
            S = [[X[a][b]-(scale//2)*(B[a][b] if base==I else 0)
                  for b in range(32)] for a in range(32)]
            assert all(S[a][b] == -S[b][a] for a in range(32) for b in range(32))
            # The coefficient of theta_a theta_b, a<b, in A_1/i is S_ab.
            # Independently differentiate the ordered exterior monomials.
            D = [[0]*32 for _ in range(32)]
            for a,b in combinations(range(32),2):
                D[a][b] += S[a][b]
                D[b][a] -= S[a][b]
                a1_total += bool(S[a][b])
            for a in range(32):
                for b in range(32):
                    actual = D[a][b]+(scale//2)*(B[a][b] if base==I else 0)
                    expected = X[a][b]
                    assert actual == expected
                    tested += 1
    # I_p G at order t^2 is the ordinary Euler contraction of the
    # chart potential A0; t^3=0 removes every higher coefficient.
    return {"origin_ring": "Q(i)[t]/(t^3)",
            "momentum_direction": list(p),
            "first_fixture_sha256": hashlib.sha256(fixture_raw).hexdigest(),
            "nonzero_Maxwell_residual_columns": len(active),
            "descendant_coefficient_checks": tested,
            "theta_quadratic_nonzero_coefficients":a1_total}

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("fixture", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--timelike", nargs=2, type=Path, metavar=("FIXTURE","FIRST_MAPS"))
    a = p.parse_args()
    raw = a.fixture.read_bytes()
    checked = verify(json.loads(raw))
    receipt = {
        "schema": "11d-unchanged-descendant-origin-off-euler-jets-v1",
        "fixture_sha256": hashlib.sha256(raw).hexdigest(),
        "ring": "Q(i)[t]/(t^2), p=t e^0",
        "curvatures": "Both are literal curls of polynomial potentials in this module.",
        "rarita_euler_counterexamples": len(checked),
        "descendant_nonzero_residual_coefficients": 0,
        "representative": checked[0],
        "descendant_coefficient_entries_checked": sum(x["degree_one_G_entries"] for x in checked),
        "scope": "The frozen matter descendant alone does not imply the ordinary Rarita Euler equation without removing origin-supported jets.",
    }
    if a.timelike:
        fixture,maps = (p.read_bytes() for p in a.timelike)
        receipt["Maxwell_origin_jets"] = verify_maxwell(fixture,json.loads(maps))
        receipt["Maxwell_origin_jets"]["first_maps_sha256"] = hashlib.sha256(maps).hexdigest()
    a.output.write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(receipt))


if __name__ == "__main__":
    main()
