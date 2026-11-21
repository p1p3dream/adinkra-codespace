#!/usr/bin/env python3
"""Authenticate the normal Clifford form and the harmonic resolution counts."""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement
import json
from math import comb
from pathlib import Path

from seal_frozen_ordinary_projective_locus import read


def r2(f, m):
    out = Counter()
    for word, c in f.items():
        for i in range(m):
            out[tuple(sorted((*word, i, i)))] += c
    return out


def lap(f):
    out = Counter()
    for word, c in f.items():
        for i, n in Counter(word).items():
            if n >= 2:
                w = list(word)
                w.remove(i)
                w.remove(i)
                out[tuple(w)] += c * n * (n-1)
    return {w:c for w,c in out.items() if c}


def check_right_inverse(m, stop):
    ncols = 0
    for d in range(stop+1):
        for w in combinations_with_replacement(range(m), d):
            source = {w: Fraction(1)}
            f = source
            correction = Counter()
            coefficient = Fraction(1, 2*(m+2*d))
            for j in range(1, d//2+2):
                t = f
                for _ in range(j):
                    t = r2(t, m)
                for word, c in t.items():
                    correction[word] += coefficient*c
                f = lap(f)
                coefficient = -coefficient / (2*(j+1)*(m+2*d-2*j))
            assert lap(correction) == source
            ncols += 1
    return ncols


def run(root):
    physical = root / "physical-fk-frozen-physical-cokernel-total-torsion-20261120" / "exact.json"
    translation = root / "physical-fk-unchanged-descendant-prolongation-20261119" / "global-translation-20261119.json"
    shell = root / "physical-dual-typed-first-local-gauge-20261119" / "frozen-physical-null-radical-extension.json"
    specs = {
        "physical_torsion": (physical, "180c03f11011f50849dafba87607038e807f6e12bf7395fa4a6b88f835df7470"),
        "translation": (translation, "a53d22f86dad4833e72c30563a72b866610eb5cd0e58760b97a8bccf3c7c5be4"),
        "physical_simple_fibre": (shell, "b148e30eb7c9f1f74bba294c633fccbf4f2744da2d4ba2d4f65732d5342829d1"),
    }
    data = {key:read(path, pin) for key,(path,pin) in specs.items()}
    B = data["translation"]["translation_i_coefficients"]
    m = 16
    for a,row in enumerate(B):
        for b, c in enumerate(row):
            x = (c[0]+c[1], c[0]-c[1])
            assert x == ((0,2) if a==b<m else (2,0) if a==b>=m else (0,0))
    D = data["physical_simple_fibre"]["physical_simple_right_active_module_dimension"]
    assert D == 2**(m//2) == 256
    def h(n):
        return comb(n+m-1,m-1) - (comb(n+m-3,m-1) if n>=2 else 0)
    series = [h(n) for n in range(25)]
    assert all(v==comb(n+14,14)+(comb(n+13,14) if n else 0)
               for n,v in enumerate(series))
    pivots = check_right_inverse(m, 2)
    assert pivots == 153
    return dict(
        schema="11d-selected-shell-normal-exact-Morita-Betti-data-v1",
        scope="Generic smooth normal DVR after unramified charge transport; not a global vertex Betti claim",
        input_sha256={key:pin for key,(_,pin) in specs.items()},
        live_normalized_radical_generators=m,
        literal_normal_bracket_entries=2*32*32,
        active_matrix_size=D,
        exact_Laplacian_right_inverse_basis_checks_through_target_degree_2=pivots,
        h_n_through_degree_24=series,
        Poincare_series="(1+z)/(1-z)^15",
        asymptotic_polynomial_growth_degree=14,
        homological_resolution_proof_in_companion_note=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.root),indent=2,sort_keys=True)+"\n")
