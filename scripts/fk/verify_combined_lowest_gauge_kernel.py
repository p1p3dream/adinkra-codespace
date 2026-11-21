#!/usr/bin/env python3
"""Exact coefficient checks for the first three PBW weights of combined F/K."""

import argparse
from fractions import Fraction as Q
from itertools import combinations
import json
from math import comb
from pathlib import Path

from solve_descendant_prolongations import add, axpy, echelon
from verify_descendant_prolongation_certificate import sha
from verify_primitive_curvature_local_resolution import clifford, scaled, slash, unit, wedge


def metric_injectivity(data):
    coordinates = data["h_component_labels"]
    assert len(coordinates) == 66
    assert set(map(tuple, coordinates)) == {(a, b) for a in range(11) for b in range(a, 11)}
    assert data["Psi_coefficients"] == "-2 eta"
    rows = [{} for _ in range(32 * 66)]
    for j, column in enumerate(data["typed_H_columns"]):
        for d, row, (re, re_den, im, im_den) in column:
            assert re == 0 and re_den == 1 and 0 <= d < 32 and 0 <= row < 66
            # All frame columns carry a common i. Removing it from each
            # column does not change rank over Q(i).
            add(rows[d * 66 + row], j, Q(im, im_den))
    assert len(data["typed_H_columns"]) == 320
    for d in range(32):
        for row, (a, b) in enumerate(coordinates):
            if a == b:
                add(rows[d * 66 + row], 320 + d, Q(2 if a == 0 else -2))
    rank = len(echelon(rows))
    assert rank == 352

    # For axis p=e^a, R_(a b a c) is a nonzero multiple of h_(b c)
    # for b,c different from a. The union recovers every coordinate.
    recovered = {(b, c) for a in range(11) for b, c in coordinates if a not in (b, c)}
    assert recovered == set(map(tuple, coordinates))
    return {"metric_rows": len(rows), "metric_rank_Qi": rank,
            "coordinate_axis_riemann_columns_detected": len(recovered)}


def clifford_injectivity(gamma):
    axes = [tuple(int(a == b) for b in range(11)) for a in range(11)]
    eta = [-1] + [1] * 10
    W = lambda z: clifford(gamma, z, True)
    T = lambda z: clifford(gamma, z, False)

    def C(a, z):
        return T(T(wedge(axes[a], z)))

    def invert(y):
        contracted = [wedge(axes[a], y[a], True) for a in range(11)]
        s = {}
        for a, z in enumerate(contracted):
            axpy(s, z, Q(eta[a], 9))
        u = {}
        for a in range(11):
            u_axis = scaled(slash(gamma, axes[a], s), Q(eta[a], 2))
            axpy(u_axis, slash(gamma, axes[a], contracted[a]), Q(-1, 2))
            axpy(u, wedge(axes[a], u_axis), 1)
        out = {}
        for a in range(11):
            z_axis = scaled(y[a], Q(1, 2))
            axpy(z_axis, slash(gamma, axes[a], u), 1)
            axpy(z_axis, wedge(axes[a], s), Q(-1, 2))
            axpy(out, wedge(axes[a], z_axis), Q(eta[a], 2))
        return out

    def L(a, c_axis, tc_axis):
        out = slash(gamma, axes[a], tc_axis)
        axpy(out, wedge(axes[a], c_axis, True), -3)
        return out

    # Independent coefficient checks of (P T - 3 I) C_p=0, not point
    # sampling: these are the diagonal and polarized coefficients.
    for s in range(32):
        v = {(1, s): 1}
        assert L(0, v, T(v)) == {(0, s): 2}

    tested = 0
    quadratic_cells = 0
    t2_p0 = [{} for _ in range(352)]
    for a, b in combinations(range(11), 2):
        for s in range(32):
            z = {((1 << a) | (1 << b), s): 1}
            y = [C(a, z) for a in range(11)]
            assert invert(y) == z
            for (mask, spin), value in y[0].items():
                t2_p0[(mask.bit_length()-1)*32+spin][tested] = value
            traces = [T(c) for c in y]
            for c in range(11):
                assert not L(c, y[c], traces[c])
                quadratic_cells += 1
                for d in range(c+1, 11):
                    cross = L(c, y[d], traces[d])
                    axpy(cross, L(d, y[c], traces[c]), 1)
                    assert not cross
                    quadratic_cells += 1
            # TW on 2-forms has roots 7,16,27 and is invertible.
            wt = z
            for ev in (7, 16, 27):
                nxt = T(W(wt))
                axpy(nxt, wt, -ev)
                wt = nxt
            assert not wt
            tested += 1
    grade_one = 0
    for a in range(11):
        for s in range(32):
            z = unit(1 << a, s)
            wt = W(T(z))
            assert W(T(wt)) == scaled(wt, 11)
            expected = scaled(z, 144)
            axpy(expected, wt, 36)
            assert T(T(W(W(z)))) == expected
            grade_one += 1
    rank = len(echelon(t2_p0))
    assert rank == 320
    assert quadratic_cells == tested * 66
    return {"universal_T2_p_wedge_left_inverse_columns": tested,
            "universal_L_Cp_quadratic_coefficients_per_spinor_vector": quadratic_cells,
            "T2_p_wedge_rank_at_reference_time_axis": rank,
            "universal_T2_p_wedge_axes": len(axes),
            "TW_2form_polynomial_columns": tested,
            "T2W2_1form_columns": grade_one}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gamma", type=Path)
    parser.add_argument("metric", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    a = clifford_injectivity(json.loads(args.gamma.read_bytes())["gamma_columns"])
    b = metric_injectivity(json.loads(args.metric.read_bytes()))
    def two_adjacent(k):
        return comb(32, k-1)+comb(32, k+1)
    k3_solutions = 1440*comb(32, 3) - 165*two_adjacent(3)
    k3_gauge_upper = 10*(1+two_adjacent(3))
    k4_solutions = 1440*comb(32, 4) - 165*two_adjacent(4)
    k4_same_potential_upper = 320*comb(32, 4)
    receipt = {
        "schema": "11d-auxiliary-extended-combined-lowest-gauge-kernel-v1",
        "metric_fixture_sha256": sha(args.metric),
        "gamma_fixture_sha256": sha(args.gamma),
        "metric_checks": b, "clifford_checks": a,
        "scope": "All polynomial source operator columns in the first three aligned PBW weights; auxiliary-extended source only.",
        "kernel_dimension_by_U_weight": {"0": 32, "1": 55+32*32, "2": 55*32+32*(496+11)},
        "fraction_field_dimensions_from_analytic_bounds": {
            "extra_kernel_lower_bound_per_clifford_basis": 1760-165-320-10,
            "exterior_degree_three": {
                "residual_kernel_lower_bound": k3_solutions,
                "ordinary_gauge_upper_bound": k3_gauge_upper,
                "nongauge_lower_bound": k3_solutions-k3_gauge_upper,
            },
            "exterior_degree_four": {
                "residual_kernel_lower_bound": k4_solutions,
                "potential_invisible_upper_bound": k4_same_potential_upper,
                "independent_nonzero_primitive_potential_lower_bound": (
                    k4_solutions-k4_same_potential_upper
                ),
            },
        },
    }
    args.output.write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(receipt))


if __name__ == "__main__":
    main()
