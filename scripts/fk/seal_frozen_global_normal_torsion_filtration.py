#!/usr/bin/env python3
"""Bind the frozen extension hypotheses and test the filtration in exact fixtures."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import comb
from pathlib import Path
from random import Random


def polynomial_matrices(rows, cols, cap):
    return [[[0] * cap for _ in range(cols)] for _ in range(rows)]


def shifted_add(dest, source, scalar, degree):
    for i in range(degree, len(dest)):
        dest[i] += scalar * source[i - degree]


def multiply(left, right):
    rows, inner, cols = len(left), len(right), len(right[0])
    cap = len(left[0][0])
    result = polynomial_matrices(rows, cols, cap)
    for i in range(rows):
        for k in range(inner):
            for j in range(cols):
                for d, v in enumerate(left[i][k]):
                    if v:
                        shifted_add(result[i][j], right[k][j], v, d)
    return result


def rank_q(matrix):
    if not matrix:
        return 0
    pivots = {}
    for sample in matrix:
        row = {j: Fraction(v) for j, v in enumerate(sample) if v}
        while row:
            j = min(row)
            a = row[j]
            if j not in pivots:
                pivots[j] = {k: v / a for k, v in row.items()}
                break
            for k, v in pivots[j].items():
                value = row.get(k, 0) - a * v
                if value:
                    row[k] = value
                else:
                    row.pop(k, None)
    return len(pivots)


def null_length(matrix, order):
    rows, cols = len(matrix), len(matrix[0])
    # Literal truncated coefficient equations, not a Smith decomposition.
    block = [[0] * (order * cols) for _ in range(order * rows)]
    for i in range(rows):
        for j in range(cols):
            for k in range(order):
                for d in range(order - k):
                    block[rows * (k + d) + i][cols * k + j] = matrix[i][j][d]
    return order * cols - rank_q(block)


def exact_controls():
    rng = Random(28227)
    cap = 6
    checks = []
    for index in range(40):
        m = rng.randrange(2, 7)
        nc = m + rng.randrange(1, 3)
        physical = rng.randrange(1, m + 1)
        e = polynomial_matrices(m + 1, m, cap)
        f = polynomial_matrices(m, nc, cap)
        exponents = [0 if i < physical else rng.choice((0, 1, 2, 3, 4, None))
                     for i in range(m)]
        for i, order in enumerate(exponents):
            e[i][i][int(i < physical)] = 1
            if order is not None:
                f[i][i][order] = 1
        generic_rank = sum(order is not None for order in exponents)

        for _ in range(7):
            a, b = rng.sample(range(m), 2)
            c, d = rng.choice((-2, -1, 1, 2)), rng.randrange(3)
            # Simultaneous basis changes in the middle free module.
            for j in range(nc):
                shifted_add(f[a][j], f[b][j], c, d)
            for row in e:
                shifted_add(row[b], row[a], -c, d)
            a, b = rng.sample(range(nc), 2)
            for row in f:
                shifted_add(row[b], row[a], c, d)
            a, b = rng.sample(range(m + 1), 2)
            for j in range(m):
                shifted_add(e[a][j], e[b][j], -c, d)

        ef = multiply(e, f)
        lengths = []
        prior_f = prior_ef = 0
        for n in range(1, cap + 1):
            assert null_length(e, n) == physical
            lf = null_length(f, n) - n * (nc - generic_rank)
            lef = null_length(ef, n) - n * (nc - generic_rank)
            assert lf == sum(min(n, x) for x in exponents if x is not None)
            assert lef - lf == physical
            if n > 1:
                assert lef - prior_ef == lf - prior_f
            lengths.append([lf, lef])
            prior_f, prior_ef = lf, lef
        checks.append({"fixture": index, "simple_physical_rank": physical,
                       "generic_source_rank": generic_rank, "source_exponents": exponents,
                       "torsion_lengths_at_each_order": lengths})

    # E has simple support, but F=q cannot reach E's reduced solution.
    # Then EF=q^2 gains a higher layer instead of only adding a simple one.
    e = f = [[[0, 1, 0, 0, 0, 0]]]
    ef = multiply(e, f)
    bad = [null_length(ef, n) - null_length(f, n) for n in range(1, cap + 1)]
    assert bad == [0, 1, 1, 1, 1, 1]
    return checks, bad


def exterior_pair_controls():
    universe = (1 << 32) - 1

    def top_pair(a, b):
        if a & b or a | b != universe:
            return 0
        inversions = sum((b & ((1 << i) - 1)).bit_count()
                         for i in range(32) if a >> i & 1)
        return (-1) ** inversions

    checked = 0
    for j in (1, 2, 3):
        for word in combinations(range(32), j):
            dual = sum(1 << i for i in word)
            coefficient = universe ^ dual
            for i in word:
                bit = 1 << i
                u = dual ^ bit
                left = (-1) ** (coefficient & (bit - 1)).bit_count()
                right = (-1) ** (u >> (i + 1)).bit_count()
                assert left * top_pair(u, coefficient | bit) == right * top_pair(dual, coefficient)
                checked += 1
    assert checked == sum(j * comb(32, j) for j in (1, 2, 3))
    return checked


def vertex_fibre(r, inputs):
    base = r / "physical-dual-typed-first-local-gauge-20261119"
    paths = {
        "right_charge_presentation": base / "frozen-selected-shell-right-presentation-20261119/sealed.json",
        "literal_metric_selector": base / "frozen-null-generator-line-lifts-20261119.json",
        "split_clifford_wedge": r / "physical-fk-corrected-line-origin-flux-20261119/sealed.json",
    }
    values = {}
    for name, path in paths.items():
        raw = path.read_bytes()
        inputs[name] = sha256(raw).hexdigest()
        values[name] = json.loads(raw)
    s = values["right_charge_presentation"]
    doc = Path(__file__).resolve().parents[2] / "docs/physical-fk-selected-null-right-charge-presentation-20261119.md"
    assert sha256(doc.read_bytes()).hexdigest() == s["mathematical_proof_sha256"]
    assert s["global_lift_receipt_sha256"] == inputs["global_selected_shell"]
    n = 11
    fourform = comb(n, 4)
    rarita = 32 * comb(n, 2) - 32 * n
    weyl = n * (n + 1) * (n + 2) * (n - 3) // 12
    assert fourform == s["generator_degree_zero_dimension"] == 330
    assert fourform * 32 - s["minimal_degree_one_relations"] == rarita == 1408
    assert s["exact_second_and_third_dimensions"][0] - 3003 == weyl == 1144
    for field in s["fields"]:
        cubic = field["other"]["exterior-cubic"]
        assert cubic["rank"] == cubic["dimension"] == 32 * weyl and cubic["kernel"] == 0
    assert values["literal_metric_selector"]["exact_metric_selector_polarization_index_pairs"] == comb(n, 2)**2
    wedge = values["split_clifford_wedge"]["arbitrary_base_change_with_exact_p_squared_zero"]
    assert wedge["T_squared_W_squared_spectral_values"] == [84, 336, 864]
    assert wedge["W_squared_constant_split_injective_columns"] == 32 * comb(n, 2)
    origin = values["split_clifford_wedge"]["independent_ordinary_target_m_adic_jets"][0]
    assert origin["momentum_nilpotence_order"] == 1
    assert origin["ordinary_curvature_image_of_Euler_kernel"] == [0, 0, 0]
    return {
        "ambient_metric_PBW_32": weyl,
        "ambient_matter_by_fourform_PBW_degree": {"32": fourform, "31": rarita, "30": weyl},
        "ambient_kernel_dimension": 2 * weyl + fourform + rarita,
        "abstract_selected_shell_fibre_dimension": fourform + rarita + weyl,
        "reachable_ordinary_curvature_dimension": 0,
        "complement_pairing_signed_exterior_checks": exterior_pair_controls(),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("results", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    r = a.results
    prior = r / "physical-fk-frozen-selected-equation-torsion-extension-20261120/sealed.json"
    data = json.loads(prior.read_bytes())
    assert data["smooth_fibre_selected_rank"] == 256
    inputs = {"exact_shell_extension": sha256(prior.read_bytes()).hexdigest()}
    payloads = {}
    for name, record in data["bound_inputs"].items():
        body = (r / record["path"]).read_bytes()
        digest = sha256(body).hexdigest()
        assert record["sha256"] == digest
        inputs[name] = digest
        payloads[name] = json.loads(body)
    normal = payloads["simple_normal_support"]
    assert normal["actual_frozen_source_reaches_entire_selected_curvature_kernel_on_every_normal_thickening"]
    assert normal["specialized_curvature_solution_rank_regular_PBW"] == 256
    assert payloads["preserved_A3_no_split"]["no_split_after_any_source_quotient_that_preserves_literal_A3"]
    u = r / "physical-fk-frame28-literal-first-lift-20261120/global-uncurled-shell/global-uncurled-shell-sealed.json"
    raw = u.read_bytes()
    assert json.loads(raw)["same_physical_curvature_solution_on_each_q_power_thickening"]
    inputs["full_uncurled_equivalence"] = sha256(raw).hexdigest()
    checks, bad = exact_controls()
    vertex = vertex_fibre(r, inputs)
    assert vertex["ambient_kernel_dimension"] == 4026
    out = {
        "schema": "11d-frozen-global-normal-torsion-filtration-v1",
        "input_sha256": inputs,
        "smooth_rank_used_from_prior_theorem": 256,
        "source_kernel_sum_for_all_q_powers": True,
        "higher_torsion_layers_inherited_canonically": True,
        "right_PBW_nonsplitting_at_all_q_powers": True,
        "global_central_splitting_at_vertex_decided": False,
        "physical_reduction_transition": "zero",
        "physical_multiplication_by_q_embedding_transition": "identity",
        "exact_matrix_controls": checks,
        "control_without_reduced_reachability_length_deltas": bad,
        "ambient_selected_vertex": vertex,
        "scope": "Bound inputs and exact small-matrix controls for the written module proof. "
                 "The ambient equation kernel at numerical zero momentum is not the "
                 "reachable curvature image or a new ordinary source K.",
    }
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(f"Checked {len(checks)*6} exact matrix/order controls and bound the 4,026-dimensional ambient vertex kernel.")


if __name__ == "__main__":
    main()
