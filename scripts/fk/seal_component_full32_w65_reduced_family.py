#!/usr/bin/env python3
"""Exact reduced W65 phase family with the fixed metric and A3 degree pairs."""
from argparse import ArgumentParser
import json
from pathlib import Path

from sympy import I, Matrix, Rational, expand, simplify, sqrt, symbols

from seal_component_euler_action_signature import sha


def seal(w65, mixed, complete):
    old, rs, full = (json.loads(path.read_bytes()) for path in (w65, mixed, complete))
    assert rs["source_sha256"]["W65"] == sha(w65)
    assert full["source_sha256"] == {"w65": sha(w65), "mixed_RS": sha(mixed)}
    assert old["cross_Hom_multiplicities"] == [
        [0, 0, 0, 1], [0, 1, 1, 0], [0, 0, 1, 0], [1, 0, 0, 1]]
    assert old["positive_W54_old_type_degrees"][3] == [1, 5, 9, 13]
    assert old["negative_vector_RS_multiplicities_by_chirality"] == [2, 2]
    m, d, e = map(Rational, old["squared_unit_positive_rows_metric_overlap_separate"])
    mt, dt, et = map(Rational, old["physical_normalized_RS_target_magnitudes_squared_metric_120create_120annihilate"])
    r, a = 6, rs["normalized_old_threeform_RS_Gram_scalar"]
    # Convert the selected highest-product input norms to unit-channel norms.
    m, d, e = m/(mt/r), d/(dt/a), e/(et/a)
    assert (m, d, e) == (1, Rational(7, 3), Rational(10, 3))
    c, s = symbols("c s", real=True)
    z = c+I*s
    T = Matrix([[1, sqrt(d)*z], [0, 0], [0, 0], [0, sqrt(e)]])
    F = Matrix([[sqrt(r), sqrt(a)]])
    # Unit-circle chart: reduce by s**2 = 1-c**2.
    def circle(poly):
        return simplify(expand(poly).subs(s**2, 1-c**2))

    A = Matrix([sqrt(r), 0, 0, sqrt(a/e)*(1-z.conjugate())])
    assert (A.H*T-F).applyfunc(simplify) == Matrix([[0, 0]])
    assert a/e == Rational(21, 5)
    excess = circle((A.H*A)[0]-1)
    assert excess == 5+Rational(42, 5)-Rational(42, 5)*c
    G = (T.H*T-F.H*F).applyfunc(circle)
    det = circle(G.det())
    endpoints = [det.subs(c, k) for k in (-1, 1)]
    assert endpoints == [-Rational(218, 3), -Rational(50, 3)]
    assert G[0, 0] == -5 and G[1, 1] == -Rational(25, 3)
    assert full["full_real_collective_Gram_inertia"] == [4128, 288, 1184]
    assert full["actual_collective_leakage_rank"] == 5536
    return {
        "schema": "11d-W65-exact-reduced-RS-phase-family-v1",
        "source_sha256": {k: sha(p) for k, p in (("w65", w65), ("mixed_RS", mixed), ("complete_leakage", complete))},
        "positive_Fock_degree_order": [1, 5, 9, 13],
        "cross_matrix_rank_over_C": 2,
        "complex_kernel_degrees": [5, 9],
        "unit_channel_row_norms_squared_metric_shared_separate": list(map(str, (m, d, e))),
        "minimal_negative_norm_squared_at_fixed_eta": str(excess),
        "minimal_negative_norm_squared_over_eta": 5,
        "mixed_Gram_determinant_in_unit_source_coordinates": str(det),
        "mixed_Gram_determinant_range": list(map(str, endpoints)),
        "combined_RS_leakage_real_inertia_all_phases": [288, 288, 0],
        "full_real_collective_Gram_inertia_all_phases": full["full_real_collective_Gram_inertia"],
        "true_collective_map_rank_all_phases": full["actual_collective_leakage_rank"],
        "scope": "fixed old metric and three-form support on the W65 timelike line, all compatible gravitino embeddings and relative three-form phases; not Lorentz/null"
    }


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    for field in ("w65", "mixed", "complete", "output"):
        p.add_argument(field, type=Path)
    a = p.parse_args()
    data = seal(a.w65, a.mixed, a.complete)
    with a.output.open("x") as f:
        json.dump(data, f, indent=2, sort_keys=True)
        f.write("\n")
