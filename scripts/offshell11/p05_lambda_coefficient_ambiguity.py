#!/usr/bin/env python3
"""Exact G2 control for the convention dependence of the lambda coefficient."""

from fractions import Fraction
from itertools import permutations
from pathlib import Path
import hashlib
import json

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P05/lambda-coefficient-ambiguity.json"
PDF = ROOT / "docs/11d-offshell-work/P05/source/2101.11671v3.pdf"


def sign_of_permutation(values):
    inversions = sum(values[a] > values[b] for a in range(len(values)) for b in range(a + 1, len(values)))
    return -1 if inversions % 2 else 1


def main():
    # One standard oriented G2 calibration. The identities tested below are
    # invariant under changing to another oriented orthonormal G2 frame.
    oriented = [((0, 1, 2), 1), ((0, 3, 4), 1), ((0, 5, 6), 1),
                ((1, 3, 5), 1), ((1, 4, 6), -1), ((2, 3, 6), -1),
                ((2, 4, 5), -1)]
    phi = {}
    for triple, value in oriented:
        for ordered in permutations(triple):
            positions = tuple(triple.index(axis) for axis in ordered)
            phi[ordered] = value * sign_of_permutation(positions)

    def f(a, b, c):
        return phi.get((a, b, c), 0)

    norm_checks = 0
    for a in range(7):
        for b in range(7):
            assert sum(f(a, j, k) * f(b, j, k) for j in range(7) for k in range(7)) == (6 if a == b else 0)
            norm_checks += 1

    antisym_checks = 0
    for i in range(7):
        for j in range(7):
            for l in range(7):
                value = Fraction(sum((int(k == i) * f(j, k, l) - int(k == j) * f(i, k, l))
                                     for k in range(7)), 2)
                assert value == -f(i, j, l)
                antisym_checks += 1

    # With the paper's weighted [ij], the psi_YY term is
    # -4i delta_(k[i) epsilon sigma_a bar(psi)_(j])^k.
    # Re-express old bar(psi) through a new field
    # bar(psi)'=bar(psi)+t phi_(j)^(kl) bar(lambda)_l.
    # The explicit bar(lambda) coefficient changes from -1/6 to -1/6-4it.
    # t=i/24 moves that coefficient to zero.
    old_coefficient = (Fraction(-1, 6), Fraction(0))
    t = (Fraction(0), Fraction(1, 24))
    new_coefficient = (old_coefficient[0] + 4 * t[1], old_coefficient[1] - 4 * t[0])
    assert new_coefficient == (Fraction(0), Fraction(0))
    wrong_t = (Fraction(0), Fraction(1, 12))
    wrong_coefficient = (old_coefficient[0] + 4 * wrong_t[1], old_coefficient[1] - 4 * wrong_t[0])
    assert wrong_coefficient == (Fraction(1, 6), Fraction(0))

    receipt = {
        "schema": "p05-lambda-coefficient-ambiguity-v1",
        "source_pdf_sha256": hashlib.sha256(PDF.read_bytes()).hexdigest(),
        "source_equations": ["arXiv:2101.11671v3 Eq.(1.5)", "Eq.(2.6)", "Eq.(2.8a)", "Appendix B Eq.(B.6)"],
        "g2_norm_phi_i_jk_phi_l_jk": "6 delta_i_l",
        "g2_norm_checks": norm_checks,
        "weighted_antisym_delta_k_i_phi_j_kl": "-phi_ijl",
        "weighted_antisym_checks": antisym_checks,
        "original_explicit_lambda_coefficient": "-1/6",
        "field_redefinition_bar_psi_j_k_shift": "t phi_j^(kl) bar_lambda_l, t=i/24",
        "coefficient_after_redefinition": "0",
        "wrong_shift_control_t": "i/12",
        "wrong_shift_control_coefficient": "1/6",
        "independent_derivation_of_source_minus_one_sixth": False,
        "boundary": "This certifies source-stated gravitino-redefinition ambiguity and a wrong-shift control. It does not derive Eq.(1.5) from prepotential Eq.(2.2c) with Wess-Zumino compensation. The source's chosen gravitino definition fixes the displayed coefficient within that convention.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(OUT)
    print(json.dumps(receipt, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
