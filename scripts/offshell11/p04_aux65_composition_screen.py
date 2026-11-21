#!/usr/bin/env python3
"""Bounded P04 symmetric-traceless 65 auxiliary composition screen."""

from __future__ import annotations

import hashlib
import json
import os
import random
from fractions import Fraction
from functools import reduce
from itertools import combinations, permutations, combinations_with_replacement
from math import gcd, lcm
from pathlib import Path

from certify_charge_channel_basis import permutation, product
import count_p04_invariant_channels as chars
from verify_p04_first_slice_rank import rref

ROOT = Path(__file__).resolve().parents[2]
LAYOUT = json.loads((ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json").read_text())["formats"]["H1760MJ1"]
SOURCE = ROOT / LAYOUT["path"]
BASIS = ROOT / "docs/11d-offshell-work/P04/charge-channels-20261030/clifford-intertwiner-basis.json"
QUOT = ROOT / "docs/11d-offshell-work/P04/charge-channels-20261030/final-degree1-quotient.json"
SAMPLED = ROOT / "docs/11d-offshell-work/P04/charge-channels-20261030/sampled-gauge-descent.json"
REDUCED = ROOT / "docs/11d-offshell-work/P04/charge-channels-20261030/frozen-defect-multiplicity.json"
OUT = ROOT / "results/direct_splitting_p04_aux65_composition_20261031/receipt.json"
ETA = [-1] + [1] * 10
IDENTITY = [(i, 1) for i in range(32)]
PAIRS = list(combinations_with_replacement(range(11), 2))
ORDERS = list(permutations("abpu"))
X0V = int(os.environ.get("P04_AUX_X0V", "1"))
X1V = int(os.environ.get("P04_AUX_X1V", "0"))
CHARGE_DUAL = int(os.environ.get("P04_AUX_CHARGE_DUAL", "0"))


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def gamma_data():
    raw = SOURCE.read_bytes()
    assert sha(SOURCE) == LAYOUT["sha256"]
    offset = 8 + 2 * 1024 * 8
    gamma = [permutation(raw[offset + 1024 * i:offset + 1024 * (i + 1)])
             for i in range(11)]
    charge = permutation(raw[offset + 11 * 1024:offset + 12 * 1024])
    return gamma, charge


def word(gamma, axes):
    out = IDENTITY
    for axis in axes:
        out = product(out, gamma[axis])
    return out


def form_spinor_pair(charge, gamma, axes, source_spin):
    return product(charge, word(gamma, axes))[source_spin]


def source_coefficients(charge, gamma, input_vector, input_spin):
    """Integral symmetric-traceless X with dual auxiliary coordinates."""
    for j, (a, b) in enumerate(PAIRS):
        if a == input_vector:
            beta, value = form_spinor_pair(charge, gamma, (b,), input_spin)
            yield j, beta, 11 * ETA[input_vector] * value
        if b == input_vector:
            beta, value = form_spinor_pair(charge, gamma, (a,), input_spin)
            yield j, beta, 11 * ETA[input_vector] * value
        if a == b:
            beta, value = form_spinor_pair(charge, gamma, (input_vector,), input_spin)
            yield j, beta, -2 * ETA[a] * value


def y_entry(gamma, order, pair, p, u, alpha, output_spin):
    a, b = pair
    factors = {"a": gamma[a], "b": gamma[b], "p": gamma[p], "u": gamma[u]}
    action = IDENTITY
    for name in order:
        action = product(action, factors[name])
    t, sign = action[alpha]
    return ETA[u] * ETA[a] * ETA[b] * sign if t == output_spin else 0


def composition_row(gamma, charge, charge_axes, p, u, v, spin_in, spin_out):
    charge_form = product(charge, word(gamma, charge_axes))
    values = [0] * len(ORDERS)
    for j, beta, xvalue in source_coefficients(charge, gamma, v, spin_in):
        alpha, projection_sign = charge_form[beta]
        pair = PAIRS[j]
        for k, order in enumerate(ORDERS):
            yvalue = y_entry(gamma, order, pair, p, u, alpha, spin_out)
            if pair[0] != pair[1]:
                yvalue += y_entry(gamma, order, pair[::-1], p, u, alpha, spin_out)
            values[k] += projection_sign * xvalue * yvalue
    return [Fraction(value, 16) for value in values]


def selected_eval(row, selected_orders):
    correction = ETA[row["output_vector_axis"]]
    for axis in row["form_axes"]:
        correction *= ETA[axis]
    return [correction * row["evaluation"][i] for i in selected_orders]


def solve_many(matrix, right):
    n = len(matrix)
    width = len(right[0])
    work = [[Fraction(x) for x in row] + [Fraction(x) for x in rhs]
            for row, rhs in zip(matrix, right)]
    for c in range(n):
        pivot = next((r for r in range(c, n) if work[r][c]), None)
        assert pivot is not None
        work[c], work[pivot] = work[pivot], work[c]
        z = work[c][c]
        work[c] = [x / z for x in work[c]]
        for r in range(n):
            if r != c and work[r][c]:
                z = work[r][c]
                work[r] = [x - z * y for x, y in zip(work[r], work[c])]
    return [[work[r][n + j] for j in range(width)] for r in range(n)]


def nullspace(matrix, ncols):
    reduced, pivots = rref(matrix, ncols)
    free = [c for c in range(ncols) if c not in pivots]
    result = []
    for c in free:
        v = [Fraction(0) for _ in range(ncols)]
        v[c] = 1
        for row, pivot in enumerate(pivots):
            v[pivot] = -reduced[row][c]
        assert all(sum(Fraction(x) * y for x, y in zip(row, v)) == 0
                   for row in matrix)
        result.append(v)
    return result


def exact_rank(matrix):
    return len(rref(matrix, len(matrix[0]))[1]) if matrix and matrix[0] else 0


def main():
    gamma, charge = gamma_data()
    basis = json.loads(BASIS.read_text())
    quotient = json.loads(QUOT.read_text())
    ext = [chars.exterior(k) for k in range(6)]
    from collections import Counter
    h = Counter(chars.add(a, b) for a, b in combinations_with_replacement(chars.VECTOR_WEIGHTS, 2))
    h[chars.ZERO] -= 1
    assert sum(h.values()) == 65
    source_hom = sum(chars.invariant_dimension(chars.convolve(chars.convolve(h, ext[1]), ext[k]))
                     for k in range(6))
    target_base = chars.convolve(chars.convolve(h, ext[1]), ext[1])
    return_hom = sum(chars.invariant_dimension(chars.convolve(target_base, ext[k]))
                     for k in range(6))
    assert (source_hom, return_hom) == (1, 3)
    # Twenty-four Clifford orders are projected to the 65 trace-free basis.
    order_witnesses = []
    rng_hom = random.Random(65001)
    for _ in range(3000):
        pair = PAIRS[rng_hom.randrange(len(PAIRS))]
        p, u, alpha = rng_hom.randrange(11), rng_hom.randrange(11), rng_hom.randrange(32)
        for spin_out in range(32):
            if pair[0] != pair[1]:
                values = [y_entry(gamma, order, pair, p, u, alpha, spin_out)
                          + y_entry(gamma, order, pair[::-1], p, u, alpha, spin_out)
                          for order in ORDERS]
            elif pair[0] != 10:
                values = [y_entry(gamma, order, pair, p, u, alpha, spin_out)
                          - ETA[pair[0]]*ETA[10]*y_entry(gamma, order, (10, 10), p, u, alpha, spin_out)
                          for order in ORDERS]
            else:
                continue
            if exact_rank([w["values"] for w in order_witnesses] + [values]) > len(order_witnesses):
                order_witnesses.append({"aux_pair": list(pair), "momentum": p,
                                        "output_vector": u, "charge_spinor": alpha,
                                        "output_spinor": spin_out, "values": values})
                if len(order_witnesses) == return_hom:
                    break
        if len(order_witnesses) == return_hom:
            break
    assert len(order_witnesses) == return_hom
    details = []
    all_candidate_coordinates = [[] for _ in range(len(ORDERS))]
    for group in basis["results"]:
        degree = group["charge_form_degree"]
        rows = group["minor_rows"]
        selected = group["selected_product_order_indices"]
        evaluation = [selected_eval(row, selected) for row in rows]
        candidate_values = []
        for row in rows:
            candidate_values.append(composition_row(gamma, charge, row["form_axes"],
                row["momentum_axis"], row["output_vector_axis"],
                row["input_vector_axis"], row["spinor_input"], row["spinor_output"]))
        coordinates = solve_many(evaluation, candidate_values)
        # Holdout is a separate bounded exact check, not a substitute for covariance.
        rng = random.Random(103 + degree)
        holdout = 0
        mismatches = []
        for _ in range(500):
            axes = tuple(sorted(rng.sample(range(11), degree)))
            p, u, v = (rng.randrange(11) for _ in range(3))
            spin_in, spin_out = rng.randrange(32), rng.randrange(32)
            actual = composition_row(gamma, charge, axes, p, u, v, spin_in, spin_out)
            factors = {"form_axes": axes, "momentum_axis": p, "output_vector_axis": u,
                       "input_vector_axis": v, "spinor_input": spin_in,
                       "spinor_output": spin_out}
            test = [0] * 24
            for i, order in enumerate(basis["candidate_orders"]):
                action = IDENTITY
                pieces = {0: word(gamma, axes), 1: gamma[p], 2: gamma[u], 3: gamma[v]}
                for kind in order:
                    action = product(action, pieces[kind])
                t, z = action[spin_in]
                test[i] = z if t == spin_out else 0
            factors["evaluation"] = test
            trial = selected_eval(factors, selected)
            expected = [sum(trial[i] * coordinates[i][j] for i in range(len(rows)))
                        for j in range(len(ORDERS))]
            if expected != actual:
                mismatches.append((factors, actual, expected))
            holdout += 1
        for j in range(len(ORDERS)):
            all_candidate_coordinates[j].extend(coordinates[i][j] for i in range(len(rows)))
        details.append({"charge_form_degree": degree, "unrestricted_dimension": len(rows),
                        "holdout_rows": holdout,
                        "holdout_mismatches": len(mismatches),
                        "first_mismatch": str(mismatches[0])[:700] if mismatches else None,
                        "candidate_coordinates": [[str(coordinates[i][j]) for i in range(len(rows))]
                                                  for j in range(len(ORDERS))]})
    if not all(g["holdout_mismatches"] == 0 for g in details):
        print([(g["charge_form_degree"], g["holdout_mismatches"], g["first_mismatch"])
               for g in details])
        raise AssertionError("holdout reconstruction failed")
    n = sum(g["unrestricted_dimension"] for g in details)
    assert n == 37
    kernel_columns = []
    quotient_indices = []
    frozen = []
    gauge_reductions = []
    sampled_groups = json.loads(SAMPLED.read_text())["results"]
    reduced_groups = json.loads(REDUCED.read_text())["groups"]
    offset = 0
    for group, sampled, reduced in zip(quotient["groups"], sampled_groups, reduced_groups):
        width = group["unrestricted_hom_dimension"]
        assert group["charge_form_degree"] == sampled["grade"] == reduced["charge_form_degree"]
        assert width == next(g["unrestricted_dimension"] for g in details
                             if g["charge_form_degree"] == group["charge_form_degree"])
        first = len(kernel_columns)
        for local in group["kernel_basis_in_37_map_coordinates"]:
            col = [Fraction(0) for _ in range(n)]
            col[offset:offset + width] = [Fraction(x) for x in local]
            kernel_columns.append(col)
        quotient_indices.extend(first + i for i in group["quotient_basis_kernel_indices"])
        frozen.extend(Fraction(int(x), 32) for x in group["frozen_numerator_quotient_coordinates"])
        free = [i for i in range(width) if i not in sampled["pivot_columns"]]
        assert len(free) == group["gauge_preserving_dimension"]
        gauge_coords = []
        for name in ("gauge_left_coordinates", "gauge_right_coordinates"):
            value = [Fraction(x) for x in reduced[name]]
            z = [value[col] / Fraction(group["kernel_basis_in_37_map_coordinates"][i][col])
                 for i, col in enumerate(free)]
            assert all(value[j] == sum(z[i] * Fraction(v[j])
                                       for i, v in enumerate(group["kernel_basis_in_37_map_coordinates"]))
                       for j in range(width))
            gauge_coords.append(z)
        gauge_rows, gauge_pivots = rref(gauge_coords, len(gauge_coords[0]))
        assert gauge_pivots == group["gauge_pivots_in_kernel_basis"]
        gauge_reductions.append((first, group["gauge_preserving_dimension"],
                                 gauge_rows, gauge_pivots, group["quotient_basis_kernel_indices"]))
        offset += width
    assert len(kernel_columns) == 26 and len(quotient_indices) == len(frozen) == 20
    equations = [[all_candidate_coordinates[j][i] for j in range(len(ORDERS))] +
                 [-kernel_columns[j][i] for j in range(26)] for i in range(37)]
    admissible = nullspace(equations, len(ORDERS) + 26)
    projected = []
    for solution in admissible:
        qcoords = []
        for first, width, gauge_rows, gauge_pivots, complement in gauge_reductions:
            z = list(solution[len(ORDERS) + first:len(ORDERS) + first + width])
            for row, pivot in zip(gauge_rows, gauge_pivots):
                factor = z[pivot]
                z = [x - factor * y for x, y in zip(z, row)]
            assert all(z[p] == 0 for p in gauge_pivots)
            qcoords.extend(z[i] for i in complement)
        projected.append(qcoords)
    rank_before = exact_rank([[v[i] for v in projected] for i in range(20)]) if projected else 0
    rank_after = exact_rank([[v[i] for v in projected] + [frozen[i]]
                             for i in range(20)])
    frozen_in_span = rank_after == rank_before
    dual = nullspace(projected, 20) if projected else [[Fraction(int(i == j)) for i in range(20)]
                                               for j in range(20)]
    witness = next(v for v in dual if sum(x * y for x, y in zip(v, frozen)) != 0)
    denominator = reduce(lcm, (x.denominator for x in witness), 1)
    primitive = [int(x * denominator) for x in witness]
    content = reduce(gcd, (abs(x) for x in primitive), 0)
    primitive = [x // content for x in primitive]
    if next(x for x in primitive if x):
        first = next(x for x in primitive if x)
        if first < 0:
            primitive = [-x for x in primitive]
    assert all(sum(x * y for x, y in zip(primitive, v)) == 0 for v in projected)
    witness_value = sum(Fraction(x) * y for x, y in zip(primitive, frozen))
    assert witness_value != 0
    result = {"passed": all(g["holdout_mismatches"] == 0 for g in details), "scope": "One free bosonic symmetric-traceless Sym2_0(V*) 65, X degree0 and Y degree1, frozen old-old laws; abstract Lorentz and selected-coordinate composition only",
              "source_hom_dimension": source_hom, "return_hom_dimension": return_hom,
              "return_clifford_order_exact_minor_rank": len(order_witnesses),
              "return_clifford_order_minor_rows": order_witnesses,
              "candidate_compositions": len(ORDERS),
              "coordinate_variance": {"input_vector_metric": True, "auxiliary_tracefree": True,
                                      "output_vector_and_aux_pair_metric": True},
              "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in (SOURCE, BASIS, QUOT, SAMPLED, REDUCED)},
              "groups": details,
              "gauge_preserving_projection_done": True,
              "gauge_preserving_candidate_combination_dimension": len(admissible),
              "projected_20_coordinate_span_rank": rank_before,
              "projected_rank_with_frozen_class": rank_after,
              "frozen_class_in_linear_composition_span": frozen_in_span,
              "primitive_20_coordinate_left_null_witness": primitive,
              "left_null_witness_on_frozen_class": str(witness_value),
              "gauge_preserving_combination_basis": [[str(x) for x in v[:len(ORDERS)]] for v in admissible],
              "projected_20_coordinate_basis": [[str(x) for x in v] for v in projected],
              "physical_closure_claim": False}
    if result["passed"]:
        OUT.parent.mkdir(parents=True, exist_ok=True)
        OUT.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    print("flags", X0V, X1V, CHARGE_DUAL,
          "holdout_mismatches", [g["holdout_mismatches"] for g in details],
          "pass", result["passed"])


if __name__ == "__main__":
    main()
