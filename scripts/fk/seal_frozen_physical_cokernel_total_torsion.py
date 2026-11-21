#!/usr/bin/env python3
"""Check the literal input for the physical torsion and non-summand theorem."""

import argparse
import json
from math import comb
from pathlib import Path

from seal_frozen_ordinary_projective_locus import read


def run(root):
    base = root / "physical-dual-typed-first-local-gauge-20261119"
    specs = {
        "translation": (
            root / "physical-fk-unchanged-descendant-prolongation-20261119"
            / "global-translation-20261119.json",
            "a53d22f86dad4833e72c30563a72b866610eb5cd0e58760b97a8bccf3c7c5be4",
        ),
        "whole_normal_support": (
            root / "physical-fk-frozen-global-normal-torsion-filtration-20261120" / "sealed.json",
            "cc17fac4fc4373db2183a2ed76dce64f74c2036eed4a37d6a8c8bcf2dc3d62b2",
        ),
        "local_equation_Smith": (
            root / "physical-component-curvature-quotient-20261119"
            / "selected-physical-normal-equation-kernel.json",
            "709c44378e10c6102f0253a7e44fe4f2ec6da2da9c40863b154bc773bd7a389e",
        ),
        "shell_presentation": (
            base / "frozen-selected-shell-right-presentation-20261119" / "sealed.json",
            "5b92c177a54efc913cffac8f9ad2020266f2ebd40248992b9f560453f2ee8aee",
        ),
        "normal_chart_transport": (
            base / "frozen-selected-S0-punctured-global-20261120" / "exact.json",
            "e7d4943362bef3ace81badacf12aa68d334f1250164bb151983e00606cbef7ea",
        ),
    }
    x = {n: read(p, h) for n, (p, h) in specs.items()}
    data = x["translation"]["translation_i_coefficients"]
    # On p=(1+t,1-t,0,...), coefficient list [constant, coefficient of t].
    line = [[(b[0] + b[1], b[0] - b[1]) for b in row] for row in data]
    assert len(line) == 32
    for a, row in enumerate(line):
        assert row == [(0, 2) if a == j < 16 else
                       (2, 0) if a == j >= 16 else (0, 0) for j in range(32)]
    # epsilon=D_0+iD_1. Suppress the common bracket phase i.
    square = [[line[0][0][i]-line[1][1][i], 2*line[0][1][i]] for i in range(2)]
    assert square == [[0, 0], [0, 0]]
    assert all(line[a][b][0] == 0 for a in (0, 1) for b in range(32))
    pairs = [(a, a + 1) for a in range(0, 16, 2)]
    for a,b in pairs:
        for c,d in pairs:
            real = tuple(line[a][c][j]-line[b][d][j] for j in range(2))
            imag = tuple(line[a][d][j]+line[b][c][j] for j in range(2))
            assert real == imag == (0,0)
        assert all(line[i][j][0] == 0 for i in (a,b) for j in range(32))
    assert x["normal_chart_transport"]["input_sha256"]["translation"] == specs["translation"][1]
    assert x["local_equation_Smith"]["equation_smith_regular_PBW"] == {
        "higher": 0, "q": 256, "unit": 2126008811264, "zero": 0
    }
    assert x["whole_normal_support"]["smooth_rank_used_from_prior_theorem"] == 256
    assert x["shell_presentation"]["generator_degree_zero_dimension"] == 330
    weights = {"G4": 36, "Rarita_curl": 37, "Riemann": 38}
    lowest = {
        name: min((w-j)//2 for j in range(33) if (w-j) % 2 == 0)
        for name, w in weights.items()
    }
    assert lowest == {"G4": 2, "Rarita_curl": 3, "Riemann": 3}
    assert [j for j in range(33) if j+2*lowest["G4"] == weights["G4"]] == [32]
    return dict(
        schema="11d-frozen-selected-equation-cokernel-total-torsion-inputs-v1",
        input_sha256={n: h for n, (_, h) in specs.items()},
        normal_bracket_matrix_entries_verified=32**2,
        isotropic_radical_charge_ordinals_and_phases=[[0, 1, 0], [1, 0, 1]],
        normal_square_real_imag_coefficients=square,
        square_zero_mutually_anticommuting_radical_pairs=[list(z) for z in pairs],
        exterior_subalgebra_pbw_dimension=2**len(pairs),
        full_algebra_free_rank_over_exterior_subalgebra=2**(32-len(pairs)),
        auxiliary_exterior_resolution_ranks_degrees_0_through_8=[
            comb(n+len(pairs)-1,len(pairs)-1) for n in range(9)],
        selected_T_Tor_residue_ranks_degrees_0_through_8=[
            256*comb(n+len(pairs)-1,len(pairs)-1) for n in range(9)],
        generator_curvature_absolute_weights=weights,
        generator_minimum_momentum_orders=lowest,
        G4_at_momentum_order_two_exterior_degree=32,
        selected_equation_positive_Smith_multiplicity=256,
        scope="Literal selected equation cokernel, not the modified S0 equations or a new source K",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.root), indent=2, sort_keys=True) + "\n")
